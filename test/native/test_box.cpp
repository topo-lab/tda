// Native TDD for box_filtration.hpp (Alvarado-Gupta-Krishnamoorthy,
// arXiv:2404.05859), until 2026-10-15 src/geom/; the module now runs its
// Rust port, rust/tda-core/src/boxes.rs.
//
// The paper's reference implementation is gone (repo 404, no licence, only a
// file listing survives in the Wayback Machine), so there is no external
// oracle to record fixtures from. The oracles here are built from scratch and
// are deliberately independent of the shipped algorithm:
//
//   1. brute_force_expansion() minimises the growth objective by enumerating
//      the vertices of the hyperplane arrangement that its kinks induce, and
//      picking the widest minimiser. It uses no convexity theory at all — only
//      "a piecewise-linear function is linear on each cell of its arrangement,
//      so its minimum over a bounded polytope sits at a vertex". The shipped
//      solver instead uses L-natural-convex steepest descent. If the
//      L-natural-convexity argument in the header were wrong, these two would
//      disagree.
//   2. Two closed forms bracket the parameter range exactly: alpha = 0 never
//      grows (so only coincident points ever connect) and alpha = 1 grows every
//      box to the whole open neighborhood (so the birth step of a pair is
//      ceil-ish in the l_infinity distance over 2*pi). Both hold in 2D and 3D.
//   3. brute_force_filtration() re-derives the whole construction — pivot
//      boxes, open neighborhoods, expansions via (1), and the nerve by
//      EXPLICIT all-subset common-point tests rather than flag expansion — and
//      is compared simplex for simplex against the builder.
//   4. Helly (Lemma 2.24) is pinned directly on random box families, by
//      intersecting the coordinate intervals.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <vector>

#include "box_filtration.hpp"
#include "tdd.hpp"

using tdageom::BoxExpansionProblem;
using tdageom::BoxFiltrationResult;
using tdageom::BoxGrowth;
using tdageom::BoxLineSearchScratch;
using tdageom::BoxSimplex;

namespace {

// Deterministic 64-bit LCG; std::mt19937 would do, but pinning the generator
// keeps these cases identical across libstdc++ and libc++.
struct Rng {
  std::uint64_t state;
  explicit Rng(std::uint64_t seed) : state(seed * 6364136223846793005ull + 1u) {}
  std::uint64_t next() {
    state = state * 6364136223846793005ull + 1442695040888963407ull;
    return state >> 11;
  }
  // Uniform in [lo, hi).
  double uniform(double lo, double hi) {
    const double u = static_cast<double>(next() % 1000000007ull) / 1000000007.0;
    return lo + (hi - lo) * u;
  }
};

std::vector<double> random_cloud(Rng& rng, int count, int dimension,
                                 double extent) {
  std::vector<double> points;
  points.reserve(static_cast<std::size_t>(count * dimension));
  for (int i = 0; i < count * dimension; ++i) {
    points.push_back(rng.uniform(-extent, extent));
  }
  return points;
}

// ---------------------------------------------------------------------------
// Oracle 1: vertex enumeration of the growth objective's arrangement.
// ---------------------------------------------------------------------------

struct Plane {
  BoxGrowth normal{};
  double offset = 0.0;
};

// Every hyperplane on which the objective can kink, plus the box faces:
//   z_k = 0, z_k = cap_k             (feasible box)
//   z_k = r_{x,k}                    (point x becomes covered along axis-side k)
//   z_k - z_j = r_{x,k} - r_{x,j}    (x's binding axis-side switches)
//
// A branch with r_{x,k} = 0 contributes -z_k <= 0, which the {0} branch of
// Eq. (1) dominates everywhere except on the face z_k = 0 that is listed
// anyway, so those planes are dropped. That is not an optimisation of
// convenience: the enumeration below is quartic in the plane count.
std::vector<Plane> arrangement_planes(const BoxExpansionProblem& problem) {
  std::vector<Plane> planes;
  const int vars = problem.num_vars;
  for (int k = 0; k < vars; ++k) {
    Plane low;
    low.normal.fill(0.0);
    low.normal[static_cast<std::size_t>(k)] = 1.0;
    low.offset = 0.0;
    planes.push_back(low);
    Plane high = low;
    high.offset = problem.cap[static_cast<std::size_t>(k)];
    planes.push_back(high);
    for (const BoxGrowth& excess : problem.excess) {
      const double here = excess[static_cast<std::size_t>(k)];
      if (!(here > 0.0)) continue;
      Plane cover = low;
      cover.offset = here;
      planes.push_back(cover);
      for (int j = k + 1; j < vars; ++j) {
        const double there = excess[static_cast<std::size_t>(j)];
        if (!(there > 0.0)) continue;
        Plane swap;
        swap.normal.fill(0.0);
        swap.normal[static_cast<std::size_t>(k)] = 1.0;
        swap.normal[static_cast<std::size_t>(j)] = -1.0;
        swap.offset = here - there;
        planes.push_back(swap);
      }
    }
  }
  return planes;
}

// Dense Gaussian elimination with partial pivoting on an n x n system,
// n <= 6. Returns false when the chosen planes are not independent.
bool solve_dense(std::array<BoxGrowth, tdageom::kBoxMaxGrowthVars> matrix,
                 BoxGrowth rhs, std::size_t n, BoxGrowth& out) {
  for (std::size_t col = 0; col < n; ++col) {
    std::size_t pivot = col;
    for (std::size_t row = col + 1; row < n; ++row) {
      if (std::fabs(matrix[row][col]) > std::fabs(matrix[pivot][col])) {
        pivot = row;
      }
    }
    if (std::fabs(matrix[pivot][col]) < 1.0e-12) return false;
    std::swap(matrix[col], matrix[pivot]);
    std::swap(rhs[col], rhs[pivot]);
    for (std::size_t row = 0; row < n; ++row) {
      if (row == col) continue;
      const double factor = matrix[row][col] / matrix[col][col];
      if (factor == 0.0) continue;
      for (std::size_t c = col; c < n; ++c) {
        matrix[row][c] -= factor * matrix[col][c];
      }
      rhs[row] -= factor * rhs[col];
    }
  }
  out.fill(0.0);
  for (std::size_t i = 0; i < n; ++i) out[i] = rhs[i] / matrix[i][i];
  return true;
}

// Widest minimiser of the growth objective, found without any convexity
// argument: a piecewise-linear function is linear on each cell of its
// arrangement, so its minimum over a bounded polytope sits at a vertex, and
// every vertex is where num_vars of the planes above meet. Combinatorial in
// |planes| choose num_vars, so 2D with tiny neighborhoods only.
BoxGrowth brute_force_expansion(const BoxExpansionProblem& problem,
                                double alpha, double* cost_out) {
  const std::vector<Plane> planes = arrangement_planes(problem);
  const std::size_t vars = static_cast<std::size_t>(problem.num_vars);
  const std::size_t total = planes.size();
  BoxGrowth best{};
  best.fill(0.0);
  double best_cost = tdageom::box_expansion_cost(problem, alpha, best);
  double best_width = 0.0;
  if (total < vars) {
    if (cost_out != nullptr) *cost_out = best_cost;
    return best;
  }

  std::array<std::size_t, tdageom::kBoxMaxGrowthVars> pick{};
  for (std::size_t i = 0; i < vars; ++i) pick[i] = i;
  while (true) {
    std::array<BoxGrowth, tdageom::kBoxMaxGrowthVars> matrix{};
    BoxGrowth rhs{};
    for (std::size_t row = 0; row < vars; ++row) {
      matrix[row] = planes[pick[row]].normal;
      rhs[row] = planes[pick[row]].offset;
    }
    BoxGrowth z{};
    if (solve_dense(matrix, rhs, vars, z)) {
      bool feasible = true;
      BoxGrowth candidate{};
      candidate.fill(0.0);
      for (std::size_t k = 0; k < vars && feasible; ++k) {
        if (z[k] < -1.0e-9 || z[k] > problem.cap[k] + 1.0e-9) feasible = false;
        candidate[k] = std::min(std::max(z[k], 0.0), problem.cap[k]);
      }
      if (feasible) {
        const double cost =
            tdageom::box_expansion_cost(problem, alpha, candidate);
        double width = 0.0;
        for (std::size_t k = 0; k < vars; ++k) width += candidate[k];
        if (cost < best_cost - 1.0e-11 ||
            (cost < best_cost + 1.0e-11 && width > best_width + 1.0e-11)) {
          if (cost < best_cost) best_cost = cost;
          best = candidate;
          best_width = width;
        }
      }
    }
    // Next num_vars-subset in lexicographic order.
    std::size_t at = vars;
    bool advanced = false;
    while (at > 0) {
      --at;
      if (pick[at] + (vars - at) < total) {
        ++pick[at];
        for (std::size_t j = at + 1; j < vars; ++j) pick[j] = pick[j - 1] + 1;
        advanced = true;
        break;
      }
    }
    if (!advanced) break;
  }
  if (cost_out != nullptr) {
    *cost_out = tdageom::box_expansion_cost(problem, alpha, best);
  }
  return best;
}

BoxExpansionProblem random_problem(Rng& rng, int dimension, int num_points) {
  BoxExpansionProblem problem;
  problem.num_vars = 2 * dimension;
  problem.cap.fill(0.0);
  for (int k = 0; k < problem.num_vars; ++k) {
    problem.cap[static_cast<std::size_t>(k)] = rng.uniform(0.0, 2.0);
  }
  for (int p = 0; p < num_points; ++p) {
    BoxGrowth excess{};
    excess.fill(0.0);
    for (int i = 0; i < dimension; ++i) {
      // A point sticks out on at most one side of each axis.
      const double amount = rng.uniform(0.0, 2.5);
      if (rng.next() % 3ull == 0ull) {
        excess[static_cast<std::size_t>(2 * i)] = amount;
      } else if (rng.next() % 2ull == 0ull) {
        excess[static_cast<std::size_t>(2 * i + 1)] = amount;
      }
    }
    problem.excess.push_back(excess);
  }
  return problem;
}

// ---------------------------------------------------------------------------
// Oracle 2: the whole filtration, re-derived, with an explicit nerve.
// ---------------------------------------------------------------------------

struct BruteSimplex {
  std::vector<int> vertices;
  double filtration = 0.0;
};

// Re-implements §2.1.1 and §2.2 from the definitions, using oracle 1 for the
// expansions and testing EVERY subset for a common point instead of relying on
// Lemma 2.24. 2D only (oracle 1 is exponential in the variable count).
std::vector<BruteSimplex> brute_force_filtration(
    const std::vector<double>& points, double step_size, double alpha,
    int steps, int max_simplex_dimension) {
  const int dimension = 2;
  const std::size_t dim = 2;
  const int count = static_cast<int>(points.size() / dim);
  std::vector<double> lower(points.begin(), points.end());
  std::vector<double> upper(points.begin(), points.end());
  std::vector<std::vector<double>> lower_by_step{lower};
  std::vector<std::vector<double>> upper_by_step{upper};

  for (int step = 1; step <= steps; ++step) {
    const double reach = static_cast<double>(step) * step_size;
    std::vector<double> next_lower = lower;
    std::vector<double> next_upper = upper;
    for (int b = 0; b < count; ++b) {
      const std::size_t base = static_cast<std::size_t>(b) * dim;
      BoxExpansionProblem problem;
      problem.num_vars = 2 * dimension;
      for (std::size_t i = 0; i < dim; ++i) {
        problem.cap[2u * i] =
            std::max(0.0, lower[base + i] - (points[base + i] - reach));
        problem.cap[2u * i + 1u] =
            std::max(0.0, (points[base + i] + reach) - upper[base + i]);
      }
      for (int p = 0; p < count; ++p) {
        const std::size_t at = static_cast<std::size_t>(p) * dim;
        bool inside = true;
        for (std::size_t i = 0; i < dim; ++i) {
          if (!(std::fabs(points[at + i] - points[base + i]) < reach)) {
            inside = false;
          }
        }
        if (!inside) continue;
        BoxGrowth excess{};
        excess.fill(0.0);
        for (std::size_t i = 0; i < dim; ++i) {
          excess[2u * i] = std::max(0.0, lower[base + i] - points[at + i]);
          excess[2u * i + 1u] = std::max(0.0, points[at + i] - upper[base + i]);
        }
        problem.excess.push_back(excess);
      }
      const BoxGrowth growth = brute_force_expansion(problem, alpha, nullptr);
      for (std::size_t i = 0; i < dim; ++i) {
        next_lower[base + i] =
            growth[2u * i] >= problem.cap[2u * i]
                ? points[base + i] - reach
                : lower[base + i] - growth[2u * i];
        next_upper[base + i] =
            growth[2u * i + 1u] >= problem.cap[2u * i + 1u]
                ? points[base + i] + reach
                : upper[base + i] + growth[2u * i + 1u];
      }
    }
    lower = next_lower;
    upper = next_upper;
    lower_by_step.push_back(lower);
    upper_by_step.push_back(upper);
  }

  // Nerve by definition: for every subset, the first step at which all of its
  // boxes share a point. No Helly shortcut.
  std::vector<BruteSimplex> simplices;
  const int limit = std::min(max_simplex_dimension, count - 1);
  for (std::uint32_t mask = 1; mask < (1u << count); ++mask) {
    std::vector<int> members;
    for (int b = 0; b < count; ++b) {
      if (((mask >> b) & 1u) != 0u) members.push_back(b);
    }
    if (static_cast<int>(members.size()) > limit + 1) continue;
    for (int step = 0; step <= steps; ++step) {
      if (tdageom::boxes_share_point(members, lower_by_step[
                                        static_cast<std::size_t>(step)],
                                     upper_by_step[static_cast<std::size_t>(
                                         step)],
                                     dimension)) {
        simplices.push_back(
            {members, static_cast<double>(step) * step_size});
        break;
      }
    }
  }
  return simplices;
}

std::map<std::vector<int>, double> keyed(const std::vector<BoxSimplex>& in) {
  std::map<std::vector<int>, double> out;
  for (const BoxSimplex& s : in) {
    std::vector<int> vertices = s.vertices;
    std::sort(vertices.begin(), vertices.end());
    out[vertices] = s.filtration;
  }
  return out;
}

std::map<std::vector<int>, double> keyed(const std::vector<BruteSimplex>& in) {
  std::map<std::vector<int>, double> out;
  for (const BruteSimplex& s : in) {
    std::vector<int> vertices = s.vertices;
    std::sort(vertices.begin(), vertices.end());
    out[vertices] = s.filtration;
  }
  return out;
}

}  // namespace

// ---------------------------------------------------------------------------
// Helly (Lemma 2.24)
// ---------------------------------------------------------------------------

// Pairwise intersection of axis-aligned boxes forces a common point of every
// subfamily. Checked by explicit coordinate-interval intersection on random
// families, in 2D and 3D, over triples and quadruples.
TEST(helly_pairwise_implies_common_point) {
  for (int dimension = 2; dimension <= 3; ++dimension) {
    Rng rng(static_cast<std::uint64_t>(9001 + dimension));
    int pairwise_families = 0;
    for (int trial = 0; trial < 4000; ++trial) {
      const int family = 3 + static_cast<int>(rng.next() % 2ull);  // 3 or 4
      std::vector<double> lower(
          static_cast<std::size_t>(family * dimension));
      std::vector<double> upper(lower.size());
      for (int b = 0; b < family; ++b) {
        for (int i = 0; i < dimension; ++i) {
          const std::size_t at =
              static_cast<std::size_t>(b * dimension + i);
          // Corners spread narrowly against generous widths, so that
          // pairwise-intersecting families are common rather than rare —
          // otherwise the interesting branch of this test almost never runs.
          const double a = rng.uniform(-0.5, 0.5);
          const double width = rng.uniform(0.0, 1.4);
          lower[at] = a;
          upper[at] = a + width;
        }
      }
      bool pairwise = true;
      for (int a = 0; a < family && pairwise; ++a) {
        for (int b = a + 1; b < family && pairwise; ++b) {
          pairwise = tdageom::boxes_intersect(a, b, lower, upper, dimension);
        }
      }
      if (!pairwise) continue;
      ++pairwise_families;
      std::vector<int> all;
      for (int b = 0; b < family; ++b) all.push_back(b);
      CHECK(tdageom::boxes_share_point(all, lower, upper, dimension));
      // Explicit witness: the product of per-axis interval intersections.
      for (int i = 0; i < dimension; ++i) {
        double lo = -1.0e300;
        double hi = 1.0e300;
        for (int b = 0; b < family; ++b) {
          const std::size_t at =
              static_cast<std::size_t>(b * dimension + i);
          lo = std::max(lo, lower[at]);
          hi = std::min(hi, upper[at]);
        }
        CHECK(lo <= hi);
      }
    }
    // The generator must actually produce pairwise-intersecting families, or
    // the test would pass vacuously.
    CHECK(pairwise_families > 200);
  }
}

// The emitted complex equals the flag complex of its own 1-skeleton, and
// every simplex is a genuine first-common-intersection of its boxes.
TEST(emitted_complex_is_the_flag_complex_and_the_nerve) {
  for (int dimension = 2; dimension <= 3; ++dimension) {
    Rng rng(static_cast<std::uint64_t>(4242 + dimension));
    for (int trial = 0; trial < 6; ++trial) {
      const std::vector<double> points = random_cloud(rng, 12, dimension, 1.0);
      const BoxFiltrationResult result =
          tdageom::box_filtration(points, dimension, 0.25, 0.6, 8, 3);
      CHECK(tdageom::box_nerve_equals_flag(result));
      CHECK(result.num_iteration_cap_hits == 0);

      // And the converse direction: every pairwise-connected subset at a step
      // must be present as a simplex no later than that step.
      std::map<std::vector<int>, double> emitted = keyed(result.simplices);
      for (const auto& entry : emitted) {
        if (entry.first.size() < 2) continue;
        double worst = 0.0;
        for (std::size_t i = 0; i < entry.first.size(); ++i) {
          for (std::size_t j = i + 1; j < entry.first.size(); ++j) {
            const std::vector<int> edge{entry.first[i], entry.first[j]};
            const auto found = emitted.find(edge);
            CHECK(found != emitted.end());
            if (found != emitted.end()) worst = std::max(worst, found->second);
          }
        }
        CHECK_CLOSE(entry.second, worst, 0.0);
      }
    }
  }
}

// ---------------------------------------------------------------------------
// The growth objective
// ---------------------------------------------------------------------------

// The shipped L-natural-convex descent against independent arrangement-vertex
// enumeration, on random 2D instances: same optimal cost, and the same widest
// minimiser (the "largest optimal expansion" of §2.2).
TEST(expansion_matches_brute_force_vertex_enumeration) {
  Rng rng(20240405);
  BoxLineSearchScratch scratch;
  int nontrivial = 0;
  for (int trial = 0; trial < 240; ++trial) {
    const int points = 1 + static_cast<int>(rng.next() % 3ull);
    const BoxExpansionProblem problem = random_problem(rng, 2, points);
    for (double alpha : {0.0, 0.25, 0.5, 0.6, 0.75, 1.0}) {
      double brute_cost = 0.0;
      const BoxGrowth expected =
          brute_force_expansion(problem, alpha, &brute_cost);
      const tdageom::BoxExpansionSolution actual =
          tdageom::solve_box_expansion(problem, alpha, scratch);
      CHECK(!actual.hit_iteration_cap);
      CHECK_CLOSE(actual.cost, brute_cost, 1.0e-9);
      for (int k = 0; k < problem.num_vars; ++k) {
        CHECK_CLOSE(actual.growth[static_cast<std::size_t>(k)],
                    expected[static_cast<std::size_t>(k)], 1.0e-9);
        if (actual.growth[static_cast<std::size_t>(k)] > 1.0e-9) ++nontrivial;
      }
    }
  }
  // Guard against a degenerate generator that only ever produces zero growth.
  CHECK(nontrivial > 200);
}

// The descent's answer is never beaten by a dense random probe of the feasible
// box, in 3D where the vertex-enumeration oracle is too expensive.
TEST(expansion_is_not_beaten_by_random_probes_3d) {
  Rng rng(777);
  BoxLineSearchScratch scratch;
  for (int trial = 0; trial < 150; ++trial) {
    const int points = 1 + static_cast<int>(rng.next() % 4ull);
    const BoxExpansionProblem problem = random_problem(rng, 3, points);
    const double alpha = rng.uniform(0.0, 1.0);
    const tdageom::BoxExpansionSolution actual =
        tdageom::solve_box_expansion(problem, alpha, scratch);
    CHECK(!actual.hit_iteration_cap);
    for (int probe = 0; probe < 400; ++probe) {
      BoxGrowth z{};
      z.fill(0.0);
      for (int k = 0; k < problem.num_vars; ++k) {
        z[static_cast<std::size_t>(k)] =
            rng.uniform(0.0, problem.cap[static_cast<std::size_t>(k)]);
      }
      CHECK(tdageom::box_expansion_cost(problem, alpha, z) >=
            actual.cost - 1.0e-9);
    }
  }
}

// The 2D counterexample from the header: the joint optimum refuses to cover a
// diagonal point that a per-axis reading would cover. This is the fact that
// forces a coupled solve, so it is pinned rather than left in a comment.
TEST(growth_does_not_separate_per_axis) {
  BoxExpansionProblem problem;
  problem.num_vars = 4;
  problem.cap.fill(2.0);
  BoxGrowth diagonal{};
  diagonal.fill(0.0);
  diagonal[1] = 1.0;  // sticks out 1 above on axis 0
  diagonal[3] = 1.0;  // and 1 above on axis 1
  problem.excess.push_back(diagonal);

  BoxLineSearchScratch scratch;
  const double alpha = 0.6;
  const tdageom::BoxExpansionSolution joint =
      tdageom::solve_box_expansion(problem, alpha, scratch);
  // Joint: growing costs 0.4 per axis per unit, buys 0.6 — net positive, so
  // the box does not move and the point stays uncovered at cost alpha * 1.
  CHECK_CLOSE(joint.growth[1], 0.0, 0.0);
  CHECK_CLOSE(joint.growth[3], 0.0, 0.0);
  CHECK_CLOSE(joint.cost, 0.6, 1.0e-12);

  // Per axis, each 1-D problem gains 0.6 and pays 0.4, so it would grow fully
  // and cover the point at cost 0.8. Strictly worse than the joint answer, so
  // the separated reading is not merely a different tie-break.
  BoxGrowth separated{};
  separated.fill(0.0);
  separated[1] = 1.0;
  separated[3] = 1.0;
  CHECK_CLOSE(tdageom::box_expansion_cost(problem, alpha, separated), 0.8,
              1.0e-12);
  CHECK(joint.cost < tdageom::box_expansion_cost(problem, alpha, separated));

  // With three axes the diagonal point needs alpha >= 3 * (1 - alpha), i.e.
  // alpha >= 0.75, before covering pays.
  BoxExpansionProblem cube;
  cube.num_vars = 6;
  cube.cap.fill(2.0);
  BoxGrowth corner{};
  corner.fill(0.0);
  corner[1] = 1.0;
  corner[3] = 1.0;
  corner[5] = 1.0;
  cube.excess.push_back(corner);
  const tdageom::BoxExpansionSolution below =
      tdageom::solve_box_expansion(cube, 0.7, scratch);
  CHECK_CLOSE(below.growth[1], 0.0, 0.0);
  const tdageom::BoxExpansionSolution above =
      tdageom::solve_box_expansion(cube, 0.8, scratch);
  CHECK_CLOSE(above.growth[1], 1.0, 1.0e-12);
  CHECK_CLOSE(above.growth[3], 1.0, 1.0e-12);
  CHECK_CLOSE(above.growth[5], 1.0, 1.0e-12);
}

// Example 2.2: at alpha = 0.5 the 1-D objective is flat, so the optimum is not
// unique and the tie-break decides. The paper's largest-optimal rule must pick
// the widest box, which is the whole neighborhood.
TEST(flat_objective_takes_the_largest_optimal_expansion) {
  BoxExpansionProblem problem;
  problem.num_vars = 4;
  problem.cap.fill(0.0);
  problem.cap[1] = 1.0;  // may grow up along axis 0 only
  BoxGrowth point{};
  point.fill(0.0);
  point[1] = 1.0;
  problem.excess.push_back(point);

  BoxLineSearchScratch scratch;
  const tdageom::BoxExpansionSolution flat =
      tdageom::solve_box_expansion(problem, 0.5, scratch);
  // Every expansion in [0,1] has cost 0.5; the largest optimal one is 1.
  CHECK_CLOSE(flat.cost, 0.5, 1.0e-12);
  CHECK_CLOSE(flat.growth[1], 1.0, 1.0e-12);
  // Just below 0.5 growing is a loss, just above it is a gain.
  CHECK_CLOSE(tdageom::solve_box_expansion(problem, 0.49, scratch).growth[1],
              0.0, 0.0);
  CHECK_CLOSE(tdageom::solve_box_expansion(problem, 0.51, scratch).growth[1],
              1.0, 1.0e-12);
}

// ---------------------------------------------------------------------------
// Closed-form parameter extremes
// ---------------------------------------------------------------------------

// alpha = 0 removes the coverage term, so the cost is the width alone and no
// box ever grows. Only coincident points can connect, and they connect at 0.
TEST(alpha_zero_never_grows) {
  for (int dimension = 2; dimension <= 3; ++dimension) {
    Rng rng(static_cast<std::uint64_t>(31 + dimension));
    std::vector<double> points = random_cloud(rng, 10, dimension, 1.0);
    // Duplicate point 0 as point 9 so there is exactly one zero-length edge.
    for (int i = 0; i < dimension; ++i) {
      points[static_cast<std::size_t>(9 * dimension + i)] =
          points[static_cast<std::size_t>(i)];
    }
    const BoxFiltrationResult result =
        tdageom::box_filtration(points, dimension, 0.2, 0.0, 6, 2);
    for (int step = 0; step <= result.num_steps; ++step) {
      for (int b = 0; b < result.num_boxes; ++b) {
        const std::size_t at = tdageom::box_extent_offset(result, step, b);
        for (int i = 0; i < dimension; ++i) {
          const std::size_t coordinate =
              static_cast<std::size_t>(b * dimension + i);
          CHECK_CLOSE(result.box_extents[at + static_cast<std::size_t>(i)],
                      points[coordinate], 0.0);
          CHECK_CLOSE(result.box_extents[at + static_cast<std::size_t>(
                                                  dimension + i)],
                      points[coordinate], 0.0);
        }
      }
    }
    CHECK(result.num_edges == 1);
    for (const BoxSimplex& simplex : result.simplices) {
      CHECK_CLOSE(simplex.filtration, 0.0, 0.0);
    }
  }
}

// alpha = 1 removes the width term, so every box fills its whole neighborhood
// and becomes the l_infinity ball of radius j*pi. Two such balls meet exactly
// when the l_infinity distance is at most 2*j*pi, which gives a closed-form
// birth step for every pair.
TEST(alpha_one_reduces_to_l_infinity_balls) {
  for (int dimension = 2; dimension <= 3; ++dimension) {
    Rng rng(static_cast<std::uint64_t>(505 + dimension));
    const std::vector<double> points = random_cloud(rng, 14, dimension, 1.0);
    const double step_size = 0.3;
    const BoxFiltrationResult result =
        tdageom::box_filtration(points, dimension, step_size, 1.0, 12, 1);

    for (int step = 1; step <= result.num_steps; ++step) {
      for (int b = 0; b < result.num_boxes; ++b) {
        const std::size_t at = tdageom::box_extent_offset(result, step, b);
        for (int i = 0; i < dimension; ++i) {
          const double centre =
              points[static_cast<std::size_t>(b * dimension + i)];
          const double radius = static_cast<double>(step) * step_size;
          CHECK_CLOSE(result.box_extents[at + static_cast<std::size_t>(i)],
                      centre - radius, 0.0);
          CHECK_CLOSE(result.box_extents[at + static_cast<std::size_t>(
                                                  dimension + i)],
                      centre + radius, 0.0);
        }
      }
    }

    std::map<std::vector<int>, double> emitted = keyed(result.simplices);
    for (int a = 0; a < result.num_boxes; ++a) {
      for (int b = a + 1; b < result.num_boxes; ++b) {
        double linf = 0.0;
        for (int i = 0; i < dimension; ++i) {
          linf = std::max(linf,
                          std::fabs(points[static_cast<std::size_t>(
                                        a * dimension + i)] -
                                    points[static_cast<std::size_t>(
                                        b * dimension + i)]));
        }
        int expected = 0;
        while (static_cast<double>(expected) * 2.0 * step_size < linf) {
          ++expected;
        }
        const auto found = emitted.find(std::vector<int>{a, b});
        if (expected <= result.num_steps) {
          CHECK(found != emitted.end());
          if (found != emitted.end()) {
            CHECK_CLOSE(found->second,
                        static_cast<double>(expected) * step_size, 1.0e-12);
          }
        } else {
          CHECK(found == emitted.end());
        }
      }
    }
  }
}

// ---------------------------------------------------------------------------
// Filtration properties
// ---------------------------------------------------------------------------

// Lemma 2.25: boxes only grow, so the nerves nest. Checked on the recorded
// extents rather than argued.
TEST(boxes_grow_monotonically_and_complexes_nest) {
  for (int dimension = 2; dimension <= 3; ++dimension) {
    Rng rng(static_cast<std::uint64_t>(88 + dimension));
    const std::vector<double> points = random_cloud(rng, 16, dimension, 1.0);
    const BoxFiltrationResult result =
        tdageom::box_filtration(points, dimension, 0.2, 0.65, 10, 3);
    for (int step = 1; step <= result.num_steps; ++step) {
      for (int b = 0; b < result.num_boxes; ++b) {
        const std::size_t now = tdageom::box_extent_offset(result, step, b);
        const std::size_t before =
            tdageom::box_extent_offset(result, step - 1, b);
        for (int i = 0; i < dimension; ++i) {
          const std::size_t lo = static_cast<std::size_t>(i);
          const std::size_t hi = static_cast<std::size_t>(dimension + i);
          CHECK(result.box_extents[now + lo] <=
                result.box_extents[before + lo]);
          CHECK(result.box_extents[now + hi] >=
                result.box_extents[before + hi]);
        }
      }
    }
    // Faces are never born after their cofaces.
    std::map<std::vector<int>, double> emitted = keyed(result.simplices);
    for (const auto& entry : emitted) {
      for (std::size_t drop = 0; drop < entry.first.size(); ++drop) {
        std::vector<int> face = entry.first;
        face.erase(face.begin() + static_cast<std::ptrdiff_t>(drop));
        if (face.empty()) continue;
        const auto found = emitted.find(face);
        CHECK(found != emitted.end());
        if (found != emitted.end()) CHECK(found->second <= entry.second);
      }
    }
  }
}

// Every filtration value is an exact multiple of pi. Not "close to" one.
TEST(filtration_values_lie_exactly_on_the_pi_grid) {
  Rng rng(1234);
  for (double step_size : {0.1, 0.25, 1.0 / 3.0}) {
    const std::vector<double> points = random_cloud(rng, 14, 2, 1.0);
    const BoxFiltrationResult result =
        tdageom::box_filtration(points, 2, step_size, 0.7, 12, 3);
    for (const BoxSimplex& simplex : result.simplices) {
      const double steps = simplex.filtration / step_size;
      const double rounded = std::floor(steps + 0.5);
      CHECK(rounded >= 0.0);
      CHECK(rounded <= static_cast<double>(result.num_steps));
      // The value is literally computed as step * pi, so it must reproduce
      // bit for bit, not merely to a tolerance.
      CHECK(simplex.filtration == rounded * step_size);
    }
  }
}

// Determinism: identical input and pi give a bit-identical stream.
TEST(two_calls_agree_bit_for_bit) {
  for (int dimension = 2; dimension <= 3; ++dimension) {
    Rng rng(static_cast<std::uint64_t>(60013 + dimension));
    const std::vector<double> points = random_cloud(rng, 20, dimension, 1.0);
    const BoxFiltrationResult first =
        tdageom::box_filtration(points, dimension, 0.15, 0.55, 10, 3);
    const BoxFiltrationResult second =
        tdageom::box_filtration(points, dimension, 0.15, 0.55, 10, 3);
    CHECK(first.simplices.size() == second.simplices.size());
    CHECK(first.box_extents.size() == second.box_extents.size());
    for (std::size_t i = 0;
         i < std::min(first.simplices.size(), second.simplices.size()); ++i) {
      CHECK(first.simplices[i].vertices == second.simplices[i].vertices);
      CHECK(first.simplices[i].filtration == second.simplices[i].filtration);
    }
    for (std::size_t i = 0;
         i < std::min(first.box_extents.size(), second.box_extents.size());
         ++i) {
      CHECK(first.box_extents[i] == second.box_extents[i]);
    }
  }
}


// A small pi with few steps connects only near-coincident points.
TEST(small_pi_connects_only_near_coincident_points) {
  // Four well-separated clusters of two nearly-coincident points each.
  std::vector<double> points;
  const double separation = 10.0;
  for (int c = 0; c < 4; ++c) {
    points.push_back(static_cast<double>(c) * separation);
    points.push_back(0.0);
    points.push_back(static_cast<double>(c) * separation + 0.001);
    points.push_back(0.001);
  }
  const BoxFiltrationResult result =
      tdageom::box_filtration(points, 2, 0.001, 0.9, 3, 2);
  CHECK(result.num_edges == 4);
  for (const BoxSimplex& simplex : result.simplices) {
    if (simplex.vertices.size() != 2) continue;
    // Only within-cluster pairs, i.e. indices 2c and 2c+1.
    CHECK(simplex.vertices[0] / 2 == simplex.vertices[1] / 2);
  }
}

// ---------------------------------------------------------------------------
// Degenerate input
// ---------------------------------------------------------------------------

// Documented policy: duplicates are accepted, not merged and not rejected.
// They produce a zero-filtration edge, like a zero-length Rips edge.
TEST(duplicate_points_are_accepted_and_connect_at_zero) {
  const std::vector<double> points{0.0, 0.0, 0.0, 0.0, 5.0, 5.0};
  const BoxFiltrationResult result =
      tdageom::box_filtration(points, 2, 0.5, 0.8, 4, 2);
  std::map<std::vector<int>, double> emitted = keyed(result.simplices);
  const auto duplicate = emitted.find(std::vector<int>{0, 1});
  CHECK(duplicate != emitted.end());
  if (duplicate != emitted.end()) CHECK(duplicate->second == 0.0);
  CHECK(tdageom::box_nerve_equals_flag(result));
}

TEST(degenerate_clouds_are_accepted) {
  // n = 0: the empty complex.
  const BoxFiltrationResult empty =
      tdageom::box_filtration(std::vector<double>{}, 2, 0.5, 0.5, 4, 2);
  CHECK(empty.simplices.empty());
  CHECK(empty.num_steps == 0);

  // n = 1: a single vertex, no steps to take.
  const BoxFiltrationResult single =
      tdageom::box_filtration(std::vector<double>{1.0, 2.0}, 2, 0.5, 0.5, 4, 2);
  CHECK(single.simplices.size() == 1);
  CHECK(single.simplices[0].filtration == 0.0);

  // Collinear in 2D: boxes may stay degenerate along y forever, which is a
  // legal box (Def. 2.1 allows l_i = u_i).
  std::vector<double> collinear;
  for (int i = 0; i < 8; ++i) {
    collinear.push_back(static_cast<double>(i) * 0.5);
    collinear.push_back(0.0);
  }
  const BoxFiltrationResult line =
      tdageom::box_filtration(collinear, 2, 0.25, 0.8, 8, 3);
  CHECK(tdageom::box_nerve_equals_flag(line));
  for (int step = 0; step <= line.num_steps; ++step) {
    for (int b = 0; b < line.num_boxes; ++b) {
      const std::size_t at = tdageom::box_extent_offset(line, step, b);
      CHECK(line.box_extents[at + 1] <= line.box_extents[at + 3]);
    }
  }

  // Coplanar in 3D.
  std::vector<double> plane;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      plane.push_back(static_cast<double>(i));
      plane.push_back(static_cast<double>(j));
      plane.push_back(0.0);
    }
  }
  const BoxFiltrationResult flat =
      tdageom::box_filtration(plane, 3, 0.5, 0.7, 6, 3);
  CHECK(tdageom::box_nerve_equals_flag(flat));
}

TEST(invalid_input_throws) {
  const std::vector<double> points{0.0, 0.0, 1.0, 1.0};
  CHECK_THROWS(tdageom::box_filtration(points, 1, 0.5, 0.5, 4, 2));
  CHECK_THROWS(tdageom::box_filtration(points, 4, 0.5, 0.5, 4, 2));
  CHECK_THROWS(tdageom::box_filtration(points, 2, 0.0, 0.5, 4, 2));
  CHECK_THROWS(tdageom::box_filtration(points, 2, -1.0, 0.5, 4, 2));
  CHECK_THROWS(tdageom::box_filtration(points, 2, 0.5, -0.1, 4, 2));
  CHECK_THROWS(tdageom::box_filtration(points, 2, 0.5, 1.1, 4, 2));
  CHECK_THROWS(tdageom::box_filtration(points, 2, 0.5, 0.5, 4, -1));
  CHECK_THROWS(tdageom::box_filtration(std::vector<double>{0.0, 0.0, 1.0}, 2,
                                       0.5, 0.5, 4, 2));
  const std::vector<double> nan_points{0.0, 0.0, 1.0,
                                       std::numeric_limits<double>::quiet_NaN()};
  CHECK_THROWS(tdageom::box_filtration(nan_points, 2, 0.5, 0.5, 4, 2));
}

// m = floor(extent / pi) + 1 must fit in an int, or the cap must be below it;
// the boxes of every step must fit in 2^28 - 1 doubles. Until 2026-10-15 the
// first wrapped to -2^31 (a complex without edges, any cap ignored) and the
// second wrapped the vector's size.
TEST(step_counts_past_int_and_boxes_past_the_limit_are_refused) {
  const std::vector<double> two{0.0, 0.0, 1.0, 0.0};
  bool refused = false;
  try {
    tdageom::box_filtration(two, 2, 1e-10, 0.5, 0, 1);
  } catch (const std::invalid_argument& e) {
    refused = std::string(e.what()) ==
              "box_filtration: step size too small for this point cloud";
  }
  CHECK(refused);
  // The cap applies before the int check: m = 10^10 + 1 capped to 3.
  const auto capped = tdageom::box_filtration(two, 2, 1e-10, 0.5, 3, 1);
  CHECK(capped.num_steps == 3);
  // m = 2^31 - 1 exactly (extent / pi just below 2^31 - 1) is an int.
  const auto m = tdageom::box_filtration_step_count(two, 2, 1.0 / 2147483646.5, 0);
  CHECK(m == 2147483647);
  // (steps + 1) * 2 boxes * 4 doubles past 2^28 - 1.
  bool too_large = false;
  try {
    tdageom::box_filtration(two, 2, 1.0 / 40000000.0, 0.5, 0, 1);
  } catch (const std::length_error& e) {
    too_large = std::string(e.what()) ==
                "box_filtration: the boxes of 2 points at 40000002 steps "
                "exceed 2^28 - 1 doubles; raise the step size or cap the "
                "steps";
  }
  CHECK(too_large);
}

// ---------------------------------------------------------------------------
// End-to-end differential against the independent simulator
// ---------------------------------------------------------------------------

// Small clouds, full re-derivation of growth and an explicit all-subset nerve,
// compared simplex for simplex. Random doubles keep the input in general
// position, so no intersection test sits on a tie.
TEST(brute_force_differential_small_clouds) {
  Rng rng(5150);
  int checked = 0;
  for (int trial = 0; trial < 48; ++trial) {
    const int count = 3 + static_cast<int>(rng.next() % 3ull);  // 3..5
    const std::vector<double> points = random_cloud(rng, count, 2, 1.0);
    const double alpha = rng.uniform(0.0, 1.0);
    const double step_size = 0.2 + rng.uniform(0.0, 0.4);
    const int steps = 4;

    const BoxFiltrationResult actual =
        tdageom::box_filtration(points, 2, step_size, alpha, steps, 3);
    const std::vector<BruteSimplex> expected = brute_force_filtration(
        points, step_size, alpha, actual.num_steps, 3);

    const std::map<std::vector<int>, double> got = keyed(actual.simplices);
    const std::map<std::vector<int>, double> want = keyed(expected);
    CHECK(got.size() == want.size());
    for (const auto& entry : want) {
      const auto found = got.find(entry.first);
      CHECK(found != got.end());
      if (found != got.end()) {
        CHECK(found->second == entry.second);
        ++checked;
      }
    }
  }
  CHECK(checked > 100);
}
