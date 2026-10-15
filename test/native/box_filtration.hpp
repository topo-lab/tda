// A NATIVE-TEST ORACLE, NOT PART OF THE MODULE (since 2026-10-15): the module
// builds the box filtration with this header's Rust port,
// rust/tda-core/src/boxes.rs (the same boxes, values, order and error texts,
// bit for bit). This file (until then src/geom/box_filtration.hpp) stays here
// as the oracle of test_box.cpp and of the native differential
// benchmarks/rust_box/differential.cpp; nothing in src/ includes it.
//
// Permissive (CGAL-free, solver-free) box filtration in R^2 and R^3.
//
// Derived from the published definition, not from reference code: the repo
// the paper advertises (github.com/pragup/Box-Filteration) returned 404 from
// the GitHub API on 2026-09-01, with no replacement on the author's account,
// and the last Wayback capture (2025-03-18) archived only the file listing,
// with no LICENSE. Nothing was transcribed, ported or vendored; there was
// nothing to transcribe from.
//
// Paper, transcribed equations cited in place:
//   E. Alvarado, P. Gupta, B. Krishnamoorthy, "Box Filtration",
//   arXiv:2404.05859.
//
//   Def. 2.1   box = axis-aligned [l_1,u_1] x ... x [l_n,u_n], l_i <= u_i,
//              degenerate (l_i = u_i) allowed.
//   §2.1.1     point cover: U(0) has one pivot box per point. Here every
//              pivot box is the degenerate box [x,x] (the l_infinity ball of
//              radius 0), which is the point-cover analogue of the radius-0
//              Euclidean ball VR starts from.
//   §2.1.1     pi-neighborhood N[j] = B(V, j*pi)
//                 = (l_1 - j*pi, u_1 + j*pi) x ... , taken around the PIVOT
//              box, not around the current expansion. "x in N" means
//              x in N ∩ X. The neighborhood is OPEN, so N[0] is empty and
//              step 0 never grows anything.
//   Eq. (1)    w_x <= min({x_i - l~_i} ∪ {u~_i - x_i} ∪ {0}); at an optimum
//              w_x is exactly that min, i.e. w_x = -d_inf(x, V~).
//   Eq. (2a)   min C_alpha(V~,N) = -alpha * sum_{x in N} w_x
//                                  + (1-alpha) * sum_i (u~_i - l~_i)
//   Eq. (2b)   s.t. u~_i >= u_i, l~_i <= l_i, and the w_x bounds above.
//              Containment in N is implicit in "expansion of V in the given
//              pi-neighborhood N" (§2.1.1); without it alpha > 1/2 would grow
//              a box past N to the bounding box of X.
//   Ex. 2.2    optimal solutions are NOT unique (alpha = 0.5 makes the 1-D
//              objective flat), hence the "largest optimal" tie-break.
//   Thm. 2.5   Sol_alpha(V,N) is a lattice: closed under box ∩ and box ∪.
//   §2.2       V[j*pi] ∈ Sol(V[(j-1)*pi], N[j]); the filtration value of a
//              simplex is j*pi, where j is the first step at which the boxes
//              involved intersect. j is taken integral "with the ease of
//              computation in mind".
//   Lem. 2.24  HELLY FOR BOXES: pairwise intersection of a finite family of
//              axis-aligned boxes implies a common point of every subfamily.
//   Lem. 2.25  boxes only grow, so the nerves nest and K(U) is a filtration.
//
// ---------------------------------------------------------------------------
// Label: nerve (= flag, by Helly for boxes); step-quantized filtration.
// ---------------------------------------------------------------------------
//
// This is the one construction in src/geom/ where the flag complex IS the
// nerve, and it is not a hedge. Lemma 2.24: if every pair of boxes meets then
// in every axis i the defining closed intervals meet pairwise, and pairwise
// intersecting closed intervals in R have a common point (max of the lower
// endpoints <= min of the upper endpoints — the 1-D Helly theorem, Helly
// number 2); the product over axes of those common points lies in every box.
// So a simplex enters when its EDGES have all entered, and that is exactly
// the nerve, with the full nerve-theorem homotopy guarantee behind it (boxes
// are convex, so every non-empty intersection is contractible: a good cover).
// Contrast the ellipsoid and wing complexes in this directory, which are flag
// complexes and are NOT nerves.
//
// Because of this the builder emits the flag complex of the box-intersection
// graph and calls it the nerve. `box_nerve_equals_flag` checks the identity
// directly (all subsets, explicit interval intersection) and the native suite
// pins it on random families in 2D and 3D.
//
// ---------------------------------------------------------------------------
// STEP QUANTIZATION — read before using the diagrams.
// ---------------------------------------------------------------------------
//
// Filtration values are exactly {0, pi, 2*pi, ..., m*pi}. Nothing else can be
// emitted. Bar endpoints are therefore GRID values, not measurements: a bar
// [2*pi, 5*pi) means "born at step 2, died at step 5", and the true
// continuous birth lies somewhere in (pi, 2*pi]. pi is a RESOLUTION
// parameter, not noise: halving pi doubles the number of steps and refines
// every endpoint. Do not compare box-filtration bar lengths against Rips or
// alpha bar lengths as if both were continuous measurements, and do not read
// a bar of length pi as a "short" feature — pi is the smallest length any
// bar can have.
//
// The quantization is the paper's own ("we assume it takes nonnegative
// integer values with the ease of computation in mind", §2.2), not ours.
// Refining pi is the only knob; there is no continuous-birth mode here.
//
// ---------------------------------------------------------------------------
// The growth LP does NOT separate per coordinate. Proof, and what we do.
// ---------------------------------------------------------------------------
//
// Axis-aligned constructions usually decouple into 1-D interval problems.
// This one does not, and the obstruction is the l_infinity distance in
// Eq. (1). Write the expansion as growth amounts z >= 0 off the current box:
// a_i = l_i - l~_i and b_i = u~_i - u_i. Then w_x = -d_inf(x, V~) and
//
//   d_inf(x, V~) = max_i max(l_i - a_i - x_i, x_i - u_i - b_i, 0),
//
// so Eq. (2a) becomes, dropping the constant |V|,
//
//   F(z) = alpha * sum_x max_k (r_{x,k} - z_k, 0) + (1-alpha) * sum_k z_k
//
// over the 2n growth variables z_k (k = one axis and one side), where
// r_{x,k} >= 0 is how far x sticks out past the current box on that axis-side.
// The size term separates; the coverage term does not, because the max over
// axes is an AND: to bring x closer you must grow in EVERY axis where it
// sticks out, simultaneously.
//
// Counterexample (2D, decisive). Pivot box [0,0]x[0,0], one other point at
// (1,1), pi large enough to reach it, alpha = 0.6. Growing by t in both axes
// costs 0.4*2t and buys 0.6*t of coverage, net +0.2t per unit: the joint
// optimum is NO GROWTH, cost 0.6. Solved per axis, each 1-D problem sees a
// point 1 away, gains 0.6 and pays 0.4, so each axis grows fully and the
// per-axis answer is the unit square, which COVERS the point. The two
// answers are not close; they are opposite. In n dimensions the joint rule
// is "cover x iff alpha >= (1-alpha) * #axes x sticks out in", and the
// per-axis rule loses the factor #axes entirely.
//
// So a coupled optimization genuinely remains — but it still needs no LP
// solver, no simplex, and no tolerance, because F has more structure than
// generic linear programming sees:
//
//   (a) F is SUBMODULAR in z. Each point contributes
//       f(z) = max_j psi_j(z_{k_j}) with every psi_j non-increasing and
//       depending on a single coordinate (psi = r_{x,k} - z_k, plus the
//       constant 0 branch). For such f, non-increasing psi gives
//         f(z ∧ z') = max(f(z), f(z'))   and   f(z ∨ z') <= min(f(z), f(z')),
//       so f(z ∧ z') + f(z ∨ z') <= f(z) + f(z'). Sums of submodular
//       functions and the modular size term stay submodular. This is exactly
//       why Sol is a lattice (Thm. 2.5) — the paper proves the lattice
//       property by a cost-sequence argument; submodularity is the reason.
//
//   (b) F is L-natural-convex: for lambda >= 0,
//         F(z) + F(z') >= F((z + lambda*1) ∧ z') + F(z ∨ (z' - lambda*1)).
//       Proof for one point's term, with P = f evaluated without the 0
//       branch: the left box gives max_k min(r_k - z_k + lambda, r_k - z'_k)
//       and the right box gives max(f(z), P(z') - lambda). If
//       f(z) >= f(z') - lambda the right term is f(z) and the left is
//       <= f(z'); otherwise the right is <= f(z') - lambda and the left is
//       <= f(z) + lambda. Either way the two sides add up. Summing over
//       points and adding the modular term preserves it.
//
// (b) is what makes this exact and cheap. For an L-natural-convex function,
// z is a GLOBAL minimizer as soon as no direction +1_S or -1_S over a subset
// S of coordinates improves it (discrete convex analysis; Murota). With
// n <= 3 there are at most 2^6 - 1 = 63 subsets, and the line search along
// 1_S is closed form: for each point, F restricted to the ray is
// max(P_x - lambda, Q_x) with P_x the best in-S slack and Q_x the best
// out-of-S slack, i.e. ONE breakpoint per point. Sorting those breakpoints
// gives the exact minimizing step. So each expansion is a handful of sorts,
// in double arithmetic, with no iterative solver anywhere.
//
// Two consequences worth stating against the paper:
//
//   * The paper's "largest optimal expansion" algorithm (§2.2) finds the
//     largest optimal box by BINARY SEARCH on a total-width lower bound P,
//     stopping at tolerance eps = 0.1, at a cost of O(log(m*n*pi)) extra LP
//     solves per step. We do not binary search. The optimal set is a lattice
//     with a unique maximum (Thm. 2.5), and that maximum is the optimum of
//     maximal total width — if two distinct optima both had maximal width
//     their box union would be optimal and strictly wider. So we reach it by
//     taking, in every line search, the LARGEST minimizing step and then
//     mopping up with zero-cost moves. That is exact, and it removes the 0.1
//     tolerance and the log factor from the complexity.
//   * The paper's k-optimal expansion algorithm exists only to cut that
//     binary search short. With the binary search gone there is nothing to
//     truncate, so it is not implemented and not needed.
//
// Cost per expansion: O(2^(2n) * |N| * log|N|) with |N| the neighborhood
// population, versus the paper's O(log(m*n*pi) * L(q)) generic LP solves with
// q = n*|X| variables. Overall O(m * |U(0)| * 2^(2n) * |N| log|N|).
//
// ---------------------------------------------------------------------------
// Determinism
// ---------------------------------------------------------------------------
//
// Output is a pure function of (points, dimension, pi, alpha, caps). The step
// index j is an integer; the intersection tests are exact double comparisons
// on interval endpoints with no epsilon; the expansion uses only +, -, *, /
// and comparisons on doubles, in a fixed order, over a fixed enumeration of
// subsets, with ties broken by lowest subset index. IEEE-754 makes those
// operations exactly rounded, so two runs — and two platforms — agree bit for
// bit. No long double (Emscripten's is a software binary128, and x87 vs ARM
// would disagree), no random_device, no reliance on container iteration
// order.
//
// The one tolerance in the file is `descent_tolerance`, a relative guard used
// to decide whether a candidate move changes the cost at all. It exists to
// keep rounding from producing a spuriously improving step that a later step
// undoes; it does not appear in any geometric predicate.
//
// ---------------------------------------------------------------------------
// Degenerate input policy
// ---------------------------------------------------------------------------
//
// Duplicate points are ACCEPTED, not rejected and not merged. Two coincident
// points get two coincident degenerate pivot boxes, which intersect at step 0,
// so the edge is born at filtration 0 and the pair contributes a zero-length
// H0 interval — the same thing Rips and Cech in this directory do with a
// zero-length edge. Nothing in the construction degrades: Lemma 2.24 holds
// for degenerate boxes (it is stated for boxes with l_i = u_i allowed), and
// the growth LP is well posed. This is deliberately NOT the k-fold cover's
// policy of throwing on coincident points; that builder throws because
// coincident sites break the order-k mosaic's combinatorics, which is a fact
// about that construction and not a repo-wide rule.
//
// Collinear and coplanar clouds, single points and n = 0 are all accepted:
// boxes may stay degenerate in some axes forever, and degenerate boxes are
// boxes (Def. 2.1). n = 0 yields the empty complex, n = 1 a single vertex.
//
// ---------------------------------------------------------------------------
// Renderer metadata
// ---------------------------------------------------------------------------
//
// `box_extents` holds every box at every step: index with box_extent_offset().
// For 2D that is one <rect> per box per step (x = l_0, y = l_1,
// width = u_0 - l_0, height = u_1 - l_1); for 3D one axis-aligned cuboid, no
// rotation. Extents may be interpolated linearly between steps for smooth
// animation — the model is discrete, so that is presentation only, exact at
// the grid points.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace tdageom {

// Ambient dimension is 2 or 3, so at most 6 growth variables (axis x side).
inline constexpr int kBoxMaxDim = 3;
inline constexpr int kBoxMaxGrowthVars = 2 * kBoxMaxDim;

using BoxGrowth = std::array<double, kBoxMaxGrowthVars>;

struct BoxSimplex {
  std::vector<int> vertices;
  double filtration = 0.0;
};

// One box-expansion instance: the LP of Eq. (2a)-(2b) reduced to its 2n
// growth variables, with the per-point weights w_x already eliminated in
// closed form (w_x = -d_inf(x, V~) at any optimum, because alpha >= 0 pushes
// every w_x to the top of its range).
struct BoxExpansionProblem {
  int num_vars = 0;              // 2 * dimension
  BoxGrowth cap{};                // how far each axis-side may still grow
  // r[p][k] >= 0: how far neighborhood point p sticks out past the current
  // box on axis-side k. Zero means "inside on that side", which makes the
  // corresponding constraint slack against w_x <= 0 and costs nothing.
  std::vector<BoxGrowth> excess;
};

struct BoxExpansionSolution {
  BoxGrowth growth{};
  double cost = 0.0;
  std::size_t descent_steps = 0;
  bool hit_iteration_cap = false;
};

// Eq. (2a) with w_x eliminated, as a function of the growth vector.
inline double box_expansion_cost(const BoxExpansionProblem& problem,
                                 double alpha, const BoxGrowth& z) {
  double coverage = 0.0;
  for (const BoxGrowth& r : problem.excess) {
    double worst = 0.0;  // the {0} branch of Eq. (1)
    for (int k = 0; k < problem.num_vars; ++k) {
      const double slack = r[static_cast<std::size_t>(k)] -
                           z[static_cast<std::size_t>(k)];
      if (slack > worst) worst = slack;
    }
    coverage += worst;
  }
  double width = 0.0;
  for (int k = 0; k < problem.num_vars; ++k) {
    width += z[static_cast<std::size_t>(k)];
  }
  return alpha * coverage + (1.0 - alpha) * width;
}

// Scratch buffers reused across line searches so one expansion does not
// allocate 126 times.
struct BoxLineSearchScratch {
  std::vector<double> in_slack;   // P_x: best slack among coordinates in S
  std::vector<double> out_slack;  // Q_x: best slack outside S, incl. the 0 branch
  std::vector<double> breaks;     // one breakpoint per point
};

struct BoxLineSearchResult {
  double step = 0.0;   // lambda >= 0
  double delta = 0.0;  // cost change at that step; <= 0 when the step is taken
};

// Exact line search of F along the ray z + direction * lambda * 1_S.
//
// Along that ray each point contributes max(P_x - direction*lambda, Q_x): a
// single breakpoint. F is therefore piecewise linear in lambda with slope
//   alpha * (count of points still on their sloped branch) * (-direction)
//   + (1-alpha) * direction * |S|,
// non-decreasing by convexity. We walk the sorted breakpoints and stop at the
// LAST one whose incoming slope is still non-positive, which lands on the
// largest minimizer of the ray — the "largest optimal" tie-break of §2.2,
// obtained without the paper's binary search on P.
inline BoxLineSearchResult box_expansion_line_search(
    const BoxExpansionProblem& problem, double alpha, const BoxGrowth& z,
    unsigned mask, int direction, BoxLineSearchScratch& scratch) {
  BoxLineSearchResult result;
  int subset_size = 0;
  double max_step = std::numeric_limits<double>::infinity();
  for (int k = 0; k < problem.num_vars; ++k) {
    if (((mask >> k) & 1u) == 0u) continue;
    ++subset_size;
    const double room = direction > 0
                            ? problem.cap[static_cast<std::size_t>(k)] -
                                  z[static_cast<std::size_t>(k)]
                            : z[static_cast<std::size_t>(k)];
    if (room < max_step) max_step = room;
  }
  if (subset_size == 0 || !(max_step > 0.0)) return result;

  const std::size_t num_points = problem.excess.size();
  scratch.in_slack.resize(num_points);
  scratch.out_slack.resize(num_points);
  scratch.breaks.clear();
  scratch.breaks.reserve(num_points);
  for (std::size_t p = 0; p < num_points; ++p) {
    const BoxGrowth& r = problem.excess[p];
    double in_best = -std::numeric_limits<double>::infinity();
    double out_best = 0.0;  // the {0} branch of Eq. (1) never leaves S's complement
    for (int k = 0; k < problem.num_vars; ++k) {
      const double slack = r[static_cast<std::size_t>(k)] -
                           z[static_cast<std::size_t>(k)];
      if (((mask >> k) & 1u) != 0u) {
        if (slack > in_best) in_best = slack;
      } else if (slack > out_best) {
        out_best = slack;
      }
    }
    scratch.in_slack[p] = in_best;
    scratch.out_slack[p] = out_best;
    // A breakpoint that rounds to zero describes a segment of zero width: the
    // point has already switched branches. Snapping it away is not cosmetic —
    // left in, the walk stops on it, advances by ~1e-16, recomputes the same
    // near-tie and advances again, which is a livelock rather than a descent.
    const double snap =
        1.0e-12 * (1.0 + std::fabs(in_best) + std::fabs(out_best));
    if (direction > 0) {
      // Growing: this point stops benefiting once lambda passes P_x - Q_x.
      const double t = in_best - out_best;
      if (t > snap) scratch.breaks.push_back(t);
    } else {
      // Shrinking: this point starts paying once lambda passes Q_x - P_x.
      const double t = out_best - in_best;
      scratch.breaks.push_back(t > snap ? t : 0.0);
    }
  }
  std::sort(scratch.breaks.begin(), scratch.breaks.end());

  const std::size_t num_breaks = scratch.breaks.size();
  // Walk the segments while the slope of F is still non-positive. The slope is
  // always a difference of alpha * (an integer count) and (1-alpha) * |S| — the
  // size term of Eq. (2a) opposes a growing direction and favours a shrinking
  // one — so the two sides are compared as products rather than as a signed
  // sum. The guard matters: the flat case of Example 2.2 is exactly a tie
  // between those two products, and at alpha = 0.6 with counts 2 and 3 the two
  // sides differ in the last bit, which would otherwise hide the tie and lose
  // the largest optimal expansion.
  const double width_term = (1.0 - alpha) * static_cast<double>(subset_size);
  double step = 0.0;
  for (std::size_t i = 0; i <= num_breaks; ++i) {
    const double coverage_term =
        direction > 0 ? alpha * static_cast<double>(num_breaks - i)
                      : alpha * static_cast<double>(i);
    const double penalty = direction > 0 ? width_term : coverage_term;
    const double benefit = direction > 0 ? coverage_term : width_term;
    const double slack = 1.0e-12 * (penalty + benefit + 1.0);
    if (penalty > benefit + slack) break;
    const double right = i < num_breaks ? scratch.breaks[i] : max_step;
    if (right >= max_step) {
      step = max_step;
      break;
    }
    step = right;
  }
  if (!(step > 0.0)) return result;

  double coverage_delta = 0.0;
  const double signed_step = static_cast<double>(direction) * step;
  for (std::size_t p = 0; p < num_points; ++p) {
    const double before = std::max(scratch.in_slack[p], scratch.out_slack[p]);
    const double after =
        std::max(scratch.in_slack[p] - signed_step, scratch.out_slack[p]);
    coverage_delta += after - before;
  }
  result.step = step;
  result.delta = alpha * coverage_delta +
                 (1.0 - alpha) * signed_step *
                     static_cast<double>(subset_size);
  return result;
}

// Relative guard separating "this move changes the cost" from rounding. Not
// a geometric tolerance: no intersection test consults it.
inline double box_descent_tolerance(double reference) {
  return 1.0e-12 * (1.0 + std::fabs(reference));
}

// Move the growth vector along a direction, landing exactly on the feasible
// box's faces. Without the snap, `z + (cap - z)` can come out a hair below
// `cap`, leaving a sliver of room that invites another vanishing step.
inline void apply_box_growth_step(const BoxExpansionProblem& problem,
                                  unsigned mask, int direction, double step,
                                  BoxGrowth& growth) {
  for (int k = 0; k < problem.num_vars; ++k) {
    if (((mask >> k) & 1u) == 0u) continue;
    const std::size_t at = static_cast<std::size_t>(k);
    const double cap = problem.cap[at];
    double moved = growth[at] + static_cast<double>(direction) * step;
    if (moved >= cap || cap - moved <= 1.0e-12 * (1.0 + cap)) moved = cap;
    if (moved <= 0.0 || moved <= 1.0e-12 * (1.0 + cap)) moved = 0.0;
    growth[at] = moved;
  }
}

// Solve Eq. (2a)-(2b) exactly and return the LARGEST optimal expansion.
//
// Phase 1 is steepest descent over the 2 * (2^(2n) - 1) directions +-1_S,
// which is exactly the local-optimality certificate for an L-natural-convex
// function: no improving +-1_S direction implies a global minimum. Phase 2
// then takes zero-cost growing moves, which strictly increase total width
// while holding the cost at its optimum, until none remain. That terminates
// at the lattice maximum of Sol: if z is optimal and z_max is the maximum,
// then z <= z_max, and translation submodularity applied to (z, z_max) with
// lambda = min_k over the coordinates where they differ shows z + lambda*1_S
// is still optimal for S the set of those coordinates — so a zero-cost move
// always exists until z = z_max.
inline BoxExpansionSolution solve_box_expansion(
    const BoxExpansionProblem& problem, double alpha,
    BoxLineSearchScratch& scratch) {
  BoxExpansionSolution solution;
  solution.growth.fill(0.0);
  solution.cost = box_expansion_cost(problem, alpha, solution.growth);
  if (problem.num_vars <= 0) return solution;

  const unsigned num_masks = 1u << problem.num_vars;
  const std::size_t iteration_cap =
      256 + 8 * problem.excess.size() +
      16 * static_cast<std::size_t>(problem.num_vars);
  const double tolerance = box_descent_tolerance(solution.cost);

  std::size_t iterations = 0;
  bool improving = true;
  while (improving) {
    if (iterations++ >= iteration_cap) {
      solution.hit_iteration_cap = true;
      break;
    }
    improving = false;
    double best_delta = -tolerance;
    double best_step = 0.0;
    unsigned best_mask = 0;
    int best_direction = 0;
    for (unsigned mask = 1; mask < num_masks; ++mask) {
      for (int direction = 1; direction >= -1; direction -= 2) {
        const BoxLineSearchResult candidate = box_expansion_line_search(
            problem, alpha, solution.growth, mask, direction, scratch);
        if (candidate.step > 0.0 && candidate.delta < best_delta) {
          best_delta = candidate.delta;
          best_step = candidate.step;
          best_mask = mask;
          best_direction = direction;
        }
      }
    }
    if (best_direction != 0) {
      apply_box_growth_step(problem, best_mask, best_direction, best_step,
                            solution.growth);
      solution.cost = box_expansion_cost(problem, alpha, solution.growth);
      ++solution.descent_steps;
      improving = true;
    }
  }

  // Phase 2: largest optimal expansion. Only growing moves, only at zero cost.
  bool widened = true;
  while (widened) {
    if (iterations++ >= iteration_cap) {
      solution.hit_iteration_cap = true;
      break;
    }
    widened = false;
    // Widest move first: total width is what phase 2 maximises, so taking the
    // largest zero-cost move available keeps the walk to a handful of steps
    // instead of chasing breakpoints one at a time.
    double best_width = 0.0;
    double best_step = 0.0;
    unsigned best_mask = 0;
    for (unsigned mask = 1; mask < num_masks; ++mask) {
      const BoxLineSearchResult candidate = box_expansion_line_search(
          problem, alpha, solution.growth, mask, 1, scratch);
      if (!(candidate.step > 0.0)) continue;
      if (!(std::fabs(candidate.delta) <= tolerance)) continue;
      int subset_size = 0;
      for (int k = 0; k < problem.num_vars; ++k) {
        if (((mask >> k) & 1u) != 0u) ++subset_size;
      }
      const double gained = candidate.step * static_cast<double>(subset_size);
      if (gained > best_width) {
        best_width = gained;
        best_step = candidate.step;
        best_mask = mask;
      }
    }
    if (best_mask != 0) {
      apply_box_growth_step(problem, best_mask, 1, best_step, solution.growth);
      solution.cost = box_expansion_cost(problem, alpha, solution.growth);
      ++solution.descent_steps;
      widened = true;
    }
  }
  return solution;
}

// Lemma 2.24, applied directly: do these boxes share a point? Exact interval
// arithmetic on the endpoints, no epsilon. `lower`/`upper` are dim-strided.
inline bool boxes_share_point(const std::vector<int>& members,
                              const std::vector<double>& lower,
                              const std::vector<double>& upper, int dimension) {
  if (members.empty()) return false;
  for (int i = 0; i < dimension; ++i) {
    double lo = -std::numeric_limits<double>::infinity();
    double hi = std::numeric_limits<double>::infinity();
    for (int b : members) {
      const std::size_t at = static_cast<std::size_t>(b) *
                                 static_cast<std::size_t>(dimension) +
                             static_cast<std::size_t>(i);
      if (lower[at] > lo) lo = lower[at];
      if (upper[at] < hi) hi = upper[at];
    }
    if (!(lo <= hi)) return false;
  }
  return true;
}

// Do two boxes meet? The pairwise case of the above, on the same endpoints.
inline bool boxes_intersect(int a, int b, const std::vector<double>& lower,
                            const std::vector<double>& upper, int dimension) {
  const std::size_t base_a = static_cast<std::size_t>(a) *
                             static_cast<std::size_t>(dimension);
  const std::size_t base_b = static_cast<std::size_t>(b) *
                             static_cast<std::size_t>(dimension);
  for (int i = 0; i < dimension; ++i) {
    const std::size_t at = static_cast<std::size_t>(i);
    const double lo = std::max(lower[base_a + at], lower[base_b + at]);
    const double hi = std::min(upper[base_a + at], upper[base_b + at]);
    if (!(lo <= hi)) return false;
  }
  return true;
}

struct BoxFiltrationResult {
  std::vector<BoxSimplex> simplices;
  // Every box at every step: see box_extent_offset(). Size is
  // (num_steps + 1) * num_boxes * 2 * dimension.
  std::vector<double> box_extents;
  int dimension = 0;
  int num_boxes = 0;
  int num_steps = 0;      // m; filtration values run over {0, pi, ..., m*pi}
  double step_size = 0.0;  // pi
  double alpha = 0.0;
  std::size_t num_edges = 0;
  int max_birth_step = 0;
  // Diagnostics from the expansion engine.
  std::size_t num_expansions = 0;
  std::size_t num_descent_steps = 0;
  std::size_t num_iteration_cap_hits = 0;  // must be 0
};

// Offset of the lower corner of `box` at `step`; the upper corner follows the
// dimension lower coordinates.
inline std::size_t box_extent_offset(const BoxFiltrationResult& result,
                                     int step, int box) {
  const std::size_t stride = 2u * static_cast<std::size_t>(result.dimension);
  const std::size_t per_step =
      stride * static_cast<std::size_t>(result.num_boxes);
  return static_cast<std::size_t>(step) * per_step +
         static_cast<std::size_t>(box) * stride;
}

// Largest number of doubles the boxes of every step may take: 2^28 - 1, the
// most a std::vector<double> holds in the 32-bit WebAssembly module (2 GiB).
// Past it the builder refuses rather than letting the size computation wrap.
inline constexpr std::size_t kBoxMaxExtentDoubles = (std::size_t{1} << 28) - 1;

// Smallest j with X ⊆ B(V, j*pi) for some pivot box V (§2.2's m), capped by
// `max_steps` when that is positive. The neighborhood is open, so we need a
// strict inequality and therefore the next integer above the ratio, not its
// ceiling. A count that does not fit in an int is refused (the step size is
// too small for the cloud), unless the cap is below it.
inline int box_filtration_step_count(const std::vector<double>& points,
                                     int dimension, double step_size,
                                     int max_steps) {
  const std::size_t count =
      points.size() / static_cast<std::size_t>(dimension);
  if (count < 2) return 0;
  double best = std::numeric_limits<double>::infinity();
  for (std::size_t p = 0; p < count; ++p) {
    double reach = 0.0;
    for (std::size_t q = 0; q < count; ++q) {
      for (int i = 0; i < dimension; ++i) {
        const double d = std::fabs(
            points[p * static_cast<std::size_t>(dimension) +
                   static_cast<std::size_t>(i)] -
            points[q * static_cast<std::size_t>(dimension) +
                   static_cast<std::size_t>(i)]);
        if (d > reach) reach = d;
      }
    }
    if (reach < best) best = reach;
  }
  if (!(best > 0.0)) return 0;
  const double ratio = best / step_size;
  if (!std::isfinite(ratio)) {
    throw std::invalid_argument(
        "box_filtration: step size too small for this point cloud");
  }
  // m = floor(ratio) + 1, compared in double: it is an integer below 2^53 or
  // a double far above any cap and any int.
  const double m = std::floor(ratio) + 1.0;
  if (max_steps > 0 && m > static_cast<double>(max_steps)) return max_steps;
  if (m > static_cast<double>(std::numeric_limits<int>::max())) {
    throw std::invalid_argument(
        "box_filtration: step size too small for this point cloud");
  }
  return static_cast<int>(m);
}

// Build the box filtration of a point cover.
//
// @param points   flat coordinates, dimension per point
// @param dimension 2 or 3
// @param step_size pi > 0, the growth increment AND the filtration grid
// @param alpha    in [0,1]; 0 never grows, 1 always grows to the whole
//                 neighborhood
// @param max_steps cap on m; <= 0 means "use the paper's m"
// @param max_simplex_dimension cap on emitted simplex dimension
inline BoxFiltrationResult box_filtration(const std::vector<double>& points,
                                          int dimension, double step_size,
                                          double alpha, int max_steps,
                                          int max_simplex_dimension) {
  if (dimension != 2 && dimension != 3) {
    throw std::invalid_argument(
        "box_filtration: dimension must be 2 or 3, got " +
        std::to_string(dimension));
  }
  if (!(step_size > 0.0) || !std::isfinite(step_size)) {
    throw std::invalid_argument("box_filtration: step size must be positive");
  }
  if (!(alpha >= 0.0) || !(alpha <= 1.0)) {
    throw std::invalid_argument("box_filtration: alpha must lie in [0,1]");
  }
  if (max_simplex_dimension < 0) {
    throw std::invalid_argument(
        "box_filtration: max_simplex_dimension must be non-negative");
  }
  if (points.size() % static_cast<std::size_t>(dimension) != 0) {
    throw std::invalid_argument(
        "box_filtration: coordinate count is not a multiple of the dimension");
  }
  for (double c : points) {
    if (!std::isfinite(c)) {
      throw std::invalid_argument(
          "box_filtration: coordinates must be finite");
    }
  }

  BoxFiltrationResult result;
  result.dimension = dimension;
  result.step_size = step_size;
  result.alpha = alpha;

  const int count =
      static_cast<int>(points.size() / static_cast<std::size_t>(dimension));
  result.num_boxes = count;
  for (int b = 0; b < count; ++b) result.simplices.push_back({{b}, 0.0});
  if (count == 0) return result;

  const int steps =
      box_filtration_step_count(points, dimension, step_size, max_steps);
  result.num_steps = steps;

  const std::size_t dim = static_cast<std::size_t>(dimension);
  const std::size_t boxes = static_cast<std::size_t>(count);
  // (steps + 1) * boxes * 2 * dim doubles, checked before it is formed (it
  // wrapped in the 32-bit module).
  if (static_cast<std::size_t>(steps) + 1u >
      kBoxMaxExtentDoubles / (boxes * 2u * dim)) {
    throw std::length_error(
        "box_filtration: the boxes of " + std::to_string(count) +
        " points at " + std::to_string(static_cast<long long>(steps) + 1) +
        " steps exceed 2^28 - 1 doubles; raise the step size or cap the "
        "steps");
  }
  // Current expansion, and the pivot boxes it grew from (both dim-strided).
  std::vector<double> lower(points.begin(), points.end());
  std::vector<double> upper(points.begin(), points.end());
  const std::vector<double>& pivot = points;

  result.box_extents.resize(static_cast<std::size_t>(steps + 1) * boxes * 2u *
                            dim);
  auto record = [&](int step) {
    for (int b = 0; b < count; ++b) {
      const std::size_t at = box_extent_offset(result, step, b);
      for (std::size_t i = 0; i < dim; ++i) {
        result.box_extents[at + i] =
            lower[static_cast<std::size_t>(b) * dim + i];
        result.box_extents[at + dim + i] =
            upper[static_cast<std::size_t>(b) * dim + i];
      }
    }
  };
  record(0);

  BoxExpansionProblem problem;
  problem.num_vars = 2 * dimension;
  BoxLineSearchScratch scratch;
  std::vector<double> next_lower(lower);
  std::vector<double> next_upper(upper);

  for (int step = 1; step <= steps; ++step) {
    const double reach = static_cast<double>(step) * step_size;
    for (int b = 0; b < count; ++b) {
      const std::size_t base = static_cast<std::size_t>(b) * dim;
      // N[j] = B(V, j*pi) around the PIVOT box, open (§2.1.1).
      problem.excess.clear();
      for (int p = 0; p < count; ++p) {
        const std::size_t at = static_cast<std::size_t>(p) * dim;
        bool inside = true;
        for (std::size_t i = 0; i < dim && inside; ++i) {
          const double lo = pivot[base + i] - reach;
          const double hi = pivot[base + i] + reach;
          inside = points[at + i] > lo && points[at + i] < hi;
        }
        if (!inside) continue;
        BoxGrowth excess{};
        excess.fill(0.0);
        for (std::size_t i = 0; i < dim; ++i) {
          const double below = lower[base + i] - points[at + i];
          const double above = points[at + i] - upper[base + i];
          excess[2u * i] = below > 0.0 ? below : 0.0;
          excess[2u * i + 1u] = above > 0.0 ? above : 0.0;
        }
        problem.excess.push_back(excess);
      }
      for (std::size_t i = 0; i < dim; ++i) {
        problem.cap[2u * i] = lower[base + i] - (pivot[base + i] - reach);
        problem.cap[2u * i + 1u] = (pivot[base + i] + reach) - upper[base + i];
        if (!(problem.cap[2u * i] > 0.0)) problem.cap[2u * i] = 0.0;
        if (!(problem.cap[2u * i + 1u] > 0.0)) problem.cap[2u * i + 1u] = 0.0;
      }

      const BoxExpansionSolution solution =
          solve_box_expansion(problem, alpha, scratch);
      ++result.num_expansions;
      result.num_descent_steps += solution.descent_steps;
      if (solution.hit_iteration_cap) ++result.num_iteration_cap_hits;

      for (std::size_t i = 0; i < dim; ++i) {
        // Snapping to the neighborhood face when the cap binds keeps the
        // alpha = 1 case exactly equal to the l_infinity ball of radius
        // j*pi, which subtraction would only reproduce up to rounding.
        next_lower[base + i] =
            solution.growth[2u * i] >= problem.cap[2u * i]
                ? pivot[base + i] - reach
                : lower[base + i] - solution.growth[2u * i];
        next_upper[base + i] =
            solution.growth[2u * i + 1u] >= problem.cap[2u * i + 1u]
                ? pivot[base + i] + reach
                : upper[base + i] + solution.growth[2u * i + 1u];
      }
    }
    lower.swap(next_lower);
    upper.swap(next_upper);
    record(step);
  }

  // Edge births. Each axis closes monotonically (boxes only grow, Lem. 2.25),
  // so the pair is born at the first step where every axis overlaps.
  const std::size_t stride = 2u * dim;
  auto extent_at = [&](int step, int b, std::size_t i, bool up) -> double {
    return result.box_extents[static_cast<std::size_t>(step) * stride * boxes +
                              static_cast<std::size_t>(b) * stride +
                              (up ? dim + i : i)];
  };

  const int max_dim = max_simplex_dimension;
  std::vector<std::vector<int>> neighbors(boxes);
  std::vector<int> birth_step(boxes * boxes, -1);
  for (int a = 0; a < count; ++a) {
    for (int b = a + 1; b < count; ++b) {
      int born = -1;
      for (int step = 0; step <= steps; ++step) {
        bool meets = true;
        for (std::size_t i = 0; i < dim && meets; ++i) {
          const double lo = std::max(extent_at(step, a, i, false),
                                     extent_at(step, b, i, false));
          const double hi = std::min(extent_at(step, a, i, true),
                                     extent_at(step, b, i, true));
          meets = lo <= hi;
        }
        if (meets) {
          born = step;
          break;
        }
      }
      if (born < 0) continue;
      birth_step[static_cast<std::size_t>(a) * boxes +
                 static_cast<std::size_t>(b)] = born;
      birth_step[static_cast<std::size_t>(b) * boxes +
                 static_cast<std::size_t>(a)] = born;
      neighbors[static_cast<std::size_t>(a)].push_back(b);
      ++result.num_edges;
      if (born > result.max_birth_step) result.max_birth_step = born;
      if (max_dim >= 1) {
        result.simplices.push_back(
            {{a, b}, static_cast<double>(born) * step_size});
      }
    }
  }
  if (max_dim < 2) return result;

  // Flag expansion. By Lemma 2.24 this IS the nerve: a subfamily of boxes
  // that meets pairwise shares a point, so no higher-order test is needed and
  // the simplex enters exactly when its last edge does.
  std::vector<BoxSimplex> frontier;
  for (int a = 0; a < count; ++a) {
    for (int b : neighbors[static_cast<std::size_t>(a)]) {
      frontier.push_back(
          {{a, b},
           static_cast<double>(
               birth_step[static_cast<std::size_t>(a) * boxes +
                          static_cast<std::size_t>(b)]) *
               step_size});
    }
  }
  for (int d = 2; d <= max_dim && !frontier.empty(); ++d) {
    std::vector<BoxSimplex> next;
    for (const BoxSimplex& simplex : frontier) {
      std::vector<int> candidates =
          neighbors[static_cast<std::size_t>(simplex.vertices.back())];
      for (std::size_t vi = 0;
           vi + 1 < simplex.vertices.size() && !candidates.empty(); ++vi) {
        const std::vector<int>& list =
            neighbors[static_cast<std::size_t>(simplex.vertices[vi])];
        std::vector<int> merged;
        std::set_intersection(candidates.begin(), candidates.end(),
                              list.begin(), list.end(),
                              std::back_inserter(merged));
        candidates.swap(merged);
      }
      for (int v : candidates) {
        double filtration = simplex.filtration;
        for (int u : simplex.vertices) {
          const double birth =
              static_cast<double>(
                  birth_step[static_cast<std::size_t>(u) * boxes +
                             static_cast<std::size_t>(v)]) *
              step_size;
          if (birth > filtration) filtration = birth;
        }
        std::vector<int> vertices = simplex.vertices;
        vertices.push_back(v);
        next.push_back({std::move(vertices), filtration});
      }
    }
    for (const BoxSimplex& simplex : next) result.simplices.push_back(simplex);
    frontier.swap(next);
  }
  return result;
}

// Direct check of the claim in the label: the emitted complex equals the flag
// complex of its own 1-skeleton AND every listed simplex really is a
// common-intersection (nerve) simplex at its filtration value. Used by the
// native suite; O(2^k) in the largest simplex, so keep the input small.
inline bool box_nerve_equals_flag(const BoxFiltrationResult& result) {
  const std::size_t dim = static_cast<std::size_t>(result.dimension);
  const std::size_t stride = 2u * dim;
  const std::size_t boxes = static_cast<std::size_t>(result.num_boxes);
  for (const BoxSimplex& simplex : result.simplices) {
    if (simplex.vertices.size() < 2) continue;
    const int step = static_cast<int>(
        std::llround(simplex.filtration / result.step_size));
    std::vector<double> lower(boxes * dim);
    std::vector<double> upper(boxes * dim);
    for (std::size_t b = 0; b < boxes; ++b) {
      for (std::size_t i = 0; i < dim; ++i) {
        const std::size_t at =
            static_cast<std::size_t>(step) * stride * boxes + b * stride;
        lower[b * dim + i] = result.box_extents[at + i];
        upper[b * dim + i] = result.box_extents[at + dim + i];
      }
    }
    // Nerve side: the whole family shares a point at its filtration value.
    if (!boxes_share_point(simplex.vertices, lower, upper,
                           result.dimension)) {
      return false;
    }
    // Flag side: it does so exactly when all pairs already do.
    for (std::size_t i = 0; i < simplex.vertices.size(); ++i) {
      for (std::size_t j = i + 1; j < simplex.vertices.size(); ++j) {
        if (!boxes_intersect(simplex.vertices[i], simplex.vertices[j], lower,
                            upper, result.dimension)) {
          return false;
        }
      }
    }
    // And it is the FIRST such step: one step earlier some pair must miss.
    if (step > 0) {
      std::vector<double> prev_lower(boxes * dim);
      std::vector<double> prev_upper(boxes * dim);
      for (std::size_t b = 0; b < boxes; ++b) {
        const std::size_t at =
            static_cast<std::size_t>(step - 1) * stride * boxes + b * stride;
        for (std::size_t i = 0; i < dim; ++i) {
          prev_lower[b * dim + i] = result.box_extents[at + i];
          prev_upper[b * dim + i] = result.box_extents[at + dim + i];
        }
      }
      if (boxes_share_point(simplex.vertices, prev_lower, prev_upper,
                            result.dimension)) {
        return false;
      }
    }
  }
  return true;
}

}  // namespace tdageom
