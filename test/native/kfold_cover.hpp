// ORACLE (test/native only). Until 2026-10-15 this file was
// src/geom/kfold_cover.hpp and part of the module; the module now runs its
// Rust port, rust/tda-core/src/kfold, which gives the same bits
// (test_rust_kfold.cpp compares them). Kept unchanged below, apart from the
// include paths, as the reference of the native tests. One statement below
// is wrong (2026-10-16): DEGENERACY POLICY point 2 calls the reading of a
// zero side sign a free choice; excluding the point instead changes the
// mosaic's values on lattice input (rust/tda-core/src/kfold/tests.rs,
// side_test_ties; WASM_HONESTY row "k-fold cover: exact-sign coverage").
//
// k-fold cover (multicover) filtration in 3D — the fixed-k slice.
//
// WHAT THIS COMPUTES
// ------------------
// For a finite X subset R^3, r >= 0 and an integer k >= 1 let
//
//     Cover_k(X, r) = { x in R^3 : |B(x, r) cap X| >= k }
//
// be the region covered by at least k balls of radius r. This header builds a
// one-parameter simplicial filtration whose persistent homology equals that of
// r |-> Cover_k(X, r) exactly — no approximation tag is needed. The model is
// the order-k Delaunay mosaic Del_k(X) filtered by the squared radius function
// R_k, and the guarantee is the "Almost Nerve" lemma of
//
//   H. Edelsbrunner and G. Osang, "The Multi-cover Persistence of Euclidean
//   Balls", SoCG 2018 (LIPIcs 99:34); journal version Discrete Comput. Geom.
//   65 (2021) 1296-1313.  [cited below as EO'18]
//
// which states Del_k(X, r) ~= Cover_k(X, r) for every r, compatibly with the
// inclusions. So sublevel-set persistence of R_k IS multicover persistence.
//
// Note that the naive "k-wise Cech complex" is NOT a model for Cover_k: k-wise
// ball intersections need not be contractible, so their nerve is not a nerve.
//
// HOW IT IS COMPUTED
// ------------------
// Implemented from the papers (no code was taken from the CGAL-bound reference
// implementation geoo89/rhomboidtiling, which is used in this repository only
// as an oracle generator for test fixtures):
//
//   H. Edelsbrunner and G. Osang, "A Simple Algorithm for Higher-order
//   Delaunay Mosaics and Alpha Shapes", arXiv:2011.03617.  [cited as EO'20]
//
// * Combinatorics (EO'20 Algorithm 1). Del_1, ..., Del_k are built level by
//   level. Each level needs exactly one ORDER-1 WEIGHTED Delaunay
//   triangulation in R^3, the package's own regular triangulation
//   (regular_triangulation.hpp; Geogram's "BPOW" until 2026-10-15). A
//   vertex of Del_j is a j-subset v subset X placed at loc(v) = (1/j) sum_{a in v} a with weight
//   wt(v) = |loc(v)|^2 - (1/j) sum_{a in v} |a|^2 (EO'20, Alg. 1 lines 18-22).
//   These weights are non-positive, hence regular_triangulation_3d_real_weights.
//   A tetrahedron sigma of that triangulation is a FIRST-GENERATION cell of
//   Del_j iff |intersection of its four j-subsets| = j - 1 (EO'20 Lemma 3);
//   its rhomboid then has A_in = that intersection and A_on = union \ A_in
//   (EO'20 Lemma 2, |A_on| = 4). The generation-g slices of that rhomboid,
//   { A_in cup Q : Q subset A_on, |Q| = g }, are cells of Del_{|A_in|+g}, and
//   feeding their vertices forward completes the vertex set of every later
//   level (EO'20 Theorem 5).
//
// * Cells. A rhomboid rho = (A_in, A_on) contributes to Del_k the slice at
//   generation g = k - |A_in|; it is a cell of dimension |A_on| - 1 when
//   1 <= g <= |A_on| - 1, and the single vertex A_in cup Q otherwise. Every
//   face of that slice is the slice of a face of rho: for disjoint
//   B, C subset A_on the face is { A_in cup B cup Q : Q subset C, |Q| = g-|B| }
//   with rhomboid (A_in cup B, C). So the whole complex, faces included, is
//   enumerated by walking the face poset of the discovered 4-rhomboids.
//
// * Radii (EO'20 Section 6, Lemma 6/7). R_k^2(rho) is the squared radius of
//   the smallest sphere that encloses A_in(rho), passes through A_on(rho), and
//   has no other point of X inside. Rhomboids of equal radius form intervals
//   [v, rho_max] in the face poset whose minimum v is a vertex; the maximum
//   satisfies R^2(rho_max) = squared circumradius of A_on(rho_max), and
//   v = A_in(rho_max) cup A_I where a in A_I iff a lies OUTSIDE the
//   circumsphere of A_on(rho_max) \ {a} (EO'20 Lemma 7 and the "Algorithm"
//   paragraph following it; on the tie see DEGENERACY POLICY point 2 below).
//   Processing rhomboids by decreasing dimension,
//   every still-unassigned rhomboid is an interval maximum, so one circumsphere
//   plus |A_on| side tests settles its whole interval. For k = 1 this reduces
//   exactly to the alpha-complex rule (an interval maximum with A_in = {} is a
//   Gabriel simplex), which is how the k = 1 output is cross-checked against
//   weighted_alpha_complex_3d.
//
// * Non-simplicial cells. Generically for k >= 2 in 3D the mosaic is not
//   simplicial: the generation-2 slice of a 4-rhomboid is an OCTAHEDRON
//   (EO'20, Figure 3). The output is a simplicial complex, so each
//   octahedron is split along one main diagonal into four tetrahedra. The
//   diagonal edge and the four interior triangles carry the octahedron's own
//   radius, so at every threshold the emitted complex is a SUBDIVISION of the
//   mosaic's sublevel set rather than a different space: below the octahedron's
//   radius none of the new simplices are present, at or above it the whole
//   (contractible) octahedron is present either way. Homology is unaffected.
//
// WHAT WAS TRIED AND REJECTED
// ---------------------------
// A tempting cheap route is to enumerate candidate 4-rhomboids as quadruples
// drawn from the ORDER-1 Delaunay neighbour graph (degree ~12 in 3D, so a few
// million candidates at n = 5000) and keep those whose circumsphere holds
// exactly k-1 points. That is CORRECT ONLY FOR k = 1. A quadruple whose
// circumsphere contains m > 0 points is a Delaunay tetrahedron of X minus
// those m points, and nothing forces its four points to be pairwise adjacent
// in Del_1(X). Measured on uniform random clouds (n = 40 and n = 80, mean
// Delaunay degree 11-12), the fraction of true 4-rhomboids whose four points
// are pairwise Del_1-adjacent is:
//
//     k = 1   100%      k = 2   35%      k = 3   16%      k = 4   9%
//
// so the pruned enumeration silently drops most of the mosaic from k = 2 on.
// test/native/test_kfold.cpp pins this as a regression guard. The complete
// enumerations are the level-by-level construction above and the exhaustive
// quadruple scan in kfold_cover_complex_3d_brute_force().
//
// SCOPE AND LIMITS
// ----------------
// * Unweighted points only. EO'20's level-by-level vertex discovery rests on
//   Theorem 5, which needs every lifted hyperplane to touch the depth-0
//   chamber; that fails for weighted points (EO'20, "Weighted setting").
//   kfold_cover_complex_3d_weighted() therefore throws unless all weights are
//   zero, rather than returning something unproven.
// * Full 3D affine rank required; degenerate (coplanar/collinear) input throws
//   with an explicit message instead of silently degrading. So does coincident
//   input: duplicate sites are rejected outright by prepare_points(). An
//   order-j site that the lifted weighted Delaunay finds redundant stops the
//   level sweep (see point 1a of the DEGENERACY POLICY): exactly cospherical
//   input (a rectangle at j = 2) is refused, and input that is only cospherical
//   to within double precision is answered by the exact enumeration.
// * The mosaic is 3-dimensional, so the emitted complex has dimension <= 3.
//
// DEGENERACY POLICY (this family is degenerate-heavy by construction: lattices
// are its flagship input, see the FCC/HCP experiment)
// ----------------------------------------------------------------------------
// 0. The output is a pure function of the input. The order-1 weighted Delaunay
//    per level breaks ties by a symbolic perturbation with the Morton rank as
//    priority (see regular_triangulation_3d_real_weights): on cospherical
//    input several regular triangulations are valid, and a choice that
//    followed a randomized insertion order (Geogram's default BRIO, as it
//    was) would make the mosaic fluctuate between two calls on exactly the
//    lattice input this family is built for. Note that determinism is not
//    general position: the RADII of a mosaic built on an exact lattice are
//    still numerically hostile (see point 3), so jitter is advisable for
//    lattice input even though the combinatorics no longer wobble.
// 1. Triangulation combinatorics are exact (filtered exact predicates).
// 1a. ... but the SITES they triangulate are lifted in double: loc = centroid of
//    the j points, wt = |loc|^2 - mean |p|^2. A cloud that lies on one sphere to
//    within ~1e-10 (the Explorer's bundled 100-point Fibonacci sphere) has
//    order-j cells smaller than that rounding can resolve, and the sweep can
//    carry a candidate into level j that is not a mosaic vertex; the lifted
//    triangulation then reports it redundant, or not, depending on the last bit (FMA contraction
//    on a native arm64 build flips it, WASM has no FMA). A redundant site means
//    the sweep's Del_j is wrong, so the sweep stops and the build decides with
//    exact signs on the INPUT points instead of the lifted ones:
//      * an exactly zero in-sphere sign (five exactly cospherical points) means
//        the order-k mosaic is not unique: refuse, as for the rectangle;
//      * otherwise the input is in general position and the exact enumeration
//        (the brute-force builder, O(n^5), at most kExactFallbackMaxPoints
//        points) is certified, and is returned with
//        diagnostics.used_exact_fallback set;
//      * above the size cap the build refuses with a message that says why.
//    test_kfold.cpp pins the bundled sphere at k = 4, 5 against the brute-force
//    oracle (labelled complex, not just the count) and run.sh builds with
//    -ffp-contract=off so the native suite sees the arithmetic the WASM has.
// 2. The A_I side test is a SIGN, and signs are decided exactly:
//      |A_on| = 1, 2 : A_I = A_on (trivially: the circumcentre of a point/of a
//                      segment lies on the same side as each defining point).
//      |A_on| = 3    : a in A_I iff the angle at a is acute, i.e.
//                      sign((b-a).(c-a)) > 0, computed by dot_diff_sign()
//                      below (not Geogram's PCK::dot_3d, which was miswired
//                      in the PSM this package used to vendor).
//      |A_on| = 4    : a in A_I iff the circumcentre of the four points lies on
//                      a's side of the plane of the other three. Expanding
//                      Cramer's rule for the circumcentre this is the degree-6
//                      polynomial sign 2*det^2 - G > 0 defined in
//                      circumcentre_side_value() below. It is evaluated in
//                      double with a relative guard and re-evaluated in exact
//                      expansion arithmetic (the Rust core's) whenever the
//                      double value falls inside the guard (counted in
//                      diagnostics.exact_sign_fallbacks).
//    The TIE (sign exactly zero) means a lies ON the circumsphere S_a of
//    A_on \ {a}, which forces S_a = S: the circumsphere of A_on \ {a} and the
//    circumsphere of A_on coincide. Both choices then satisfy the hypothesis of
//    EO'20 Lemma 7 ("the smallest enclosing sphere of A_I that excludes
//    A_on \ A_I is the circumsphere of A_on"), so the tie is a free choice and
//    NOT a wrong answer either way: the equal-radius family is strictly larger
//    than one interval, and whichever half this interval does not cover is
//    picked up by the sweep as an interval maximum of its own with the same
//    radius R^2 = R^2(S_a) = R^2(S). This code resolves the tie towards
//    inclusion (a in A_I); the alternative would produce the same radii. The
//    test kfold_exact_side_test_fires_inside_a_mosaic pins that on a cloud
//    that really contains such a tie, against the alpha complex at k = 1 and
//    the brute-force builder at k = 2.
// 3. Radius VALUES are constructions, not signs, and are computed in double.
//    Near-degenerate quadruples on lattice-like input have mathematically
//    genuine but astronomically large circumspheres (radius ~ 1/sagitta); on a
//    jittered FCC lattice roughly a tenth of all cells exceed 1e12. Those
//    values carry no usable digits in double, so a scale-aware bound is applied:
//    squared radii above kRadiusBoundFactor * (bounding-box diagonal)^2 are
//    replaced by +infinity. diagnostics.clamped_cells counts the mosaic CELLS
//    that come out non-finite, not the circumspheres that tripped the bound:
//    one interval maximum over the bound hands +infinity to its whole interval,
//    so the two numbers differ by roughly the interval size. The
//    factor 4 is chosen because r >= 2 * diam(X) already makes Cover_k a single
//    contractible blob (every ball of radius diam(X) centred at a data point
//    contains all of X), so no feature of the filtration can be born or die
//    beyond the bound — the clamp discards only numerically meaningless late
//    junk cells, and it is applied identically to the oracle in the fixtures.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../../src/geom/regular_triangulation.hpp"
#include "../../src/geom/rust_geometry.hpp"

// The exact signs below are the Rust core's (rust/tda-core/src/triangulation:
// predicates.rs, exact.rs), through the C ABI of rust/tda-core-c
// (src/triangulation.rs); until 2026-10-15 they were Geogram's PCK
// predicates and expansion_nt arithmetic, in the same conventions.
extern "C" {
std::int32_t tda_orient3d(const double* p0, const double* p1, const double* p2, const double* p3);
TdaCells tda_exact_signs_check_range(const double* points, std::size_t len);
std::int32_t tda_side4_3d(const double* p0, const double* p1, const double* p2, const double* p3,
                          const double* p4);
std::int32_t tda_in_sphere_3d_sos(const double* p0, const double* p1, const double* p2, const double* p3,
                                  const double* p4, std::uint32_t i0, std::uint32_t i1, std::uint32_t i2,
                                  std::uint32_t i3, std::uint32_t i4);
std::int32_t tda_dot_diff_sign(const double* a, const double* b, const double* c);
std::int32_t tda_circumcentre_side_sign(const double* q0, const double* q1, const double* q2,
                                        const double* q3);
}

namespace tdageom {

struct KFoldSimplex {
  // Indices into KFoldCoverComplex::mosaic_vertices, ascending.
  std::vector<int> vertices;
  // Squared radius R_k^2 (+infinity for cells beyond the degeneracy bound).
  double filtration = 0;
};

struct KFoldDiagnostics {
  int k = 0;
  std::size_t num_points = 0;
  // Mosaic vertices = k-subsets of the input with a non-empty order-k Voronoi
  // domain.
  std::size_t num_mosaic_vertices = 0;
  // Cells of Del_k before the octahedron split (vertices included), counted
  // over ALL radii — before max_squared_radius / max_simplex_dim filtering.
  std::size_t num_mosaic_cells = 0;
  // The same count split by cell dimension 0..3.
  std::array<std::size_t, 4> mosaic_cells_by_dim{};
  std::size_t num_octahedra = 0;
  // 4-rhomboids discovered by the level sweep (all orders).
  std::size_t num_top_rhomboids = 0;
  // Mosaic cells (vertices included) whose squared radius came out
  // non-finite because it exceeded the scale-aware bound, counted over ALL
  // radii like the cell counts above. One interval maximum over the bound
  // hands +infinity to every cell in its interval, so this is larger than the
  // number of circumspheres that tripped the bound.
  std::size_t clamped_cells = 0;
  // A_I side tests that fell inside the floating-point guard and were redone
  // in exact expansion arithmetic.
  std::size_t exact_sign_fallbacks = 0;
  // Interval anomalies: rhomboids left without a radius by the interval sweep,
  // plus mosaic cells that could not be emitted because one of their vertices
  // was missing (must be 0 for input in general position).
  std::size_t interval_anomalies = 0;
  // Vertices that the per-level weighted Delaunay reported as redundant.
  // Non-zero only together with `used_exact_fallback`: a redundant site means
  // the level sweep's picture of Del_j is wrong, so the sweep stops and
  // kfold_cover_complex_3d either certifies the mosaic with exact predicates
  // or, if the input is exactly degenerate, throws (see
  // discover_top_rhomboids_by_levels and kfold_cover_complex_3d).
  std::size_t hidden_level_vertices = 0;
  // True when the level sweep could not be certified and the top rhomboids
  // were found by the exact brute-force enumeration instead. The result is the
  // exact-oracle result; the path is O(n^5), so it is bounded by
  // kExactFallbackMaxPoints.
  bool used_exact_fallback = false;
  // Simplices emitted more than once (must be 0).
  std::size_t duplicate_simplices = 0;
  // The bound described in DEGENERACY POLICY above.
  double squared_radius_bound = 0;
};

struct KFoldCoverComplex {
  // mosaic_vertices[i] is the sorted k-subset of input point indices whose
  // order-k Voronoi domain is dual to mosaic vertex i.
  std::vector<std::vector<int>> mosaic_vertices;
  // Closed simplicial complex over those vertex indices, faces included.
  std::vector<KFoldSimplex> simplices;
  KFoldDiagnostics diagnostics;
};

namespace detail_kfold {

// See the DEGENERACY POLICY note in the file header.
constexpr double kRadiusBoundFactor = 4.0;
// Relative guard on the degree-6 circumcentre side value before escalating to
// exact arithmetic. The double evaluation of a degree-6 form loses at most a
// few units in the last place per operation; 1e-12 of the magnitude sum is
// several orders of magnitude above that, so the exact path is entered
// whenever the double sign could conceivably be wrong.
constexpr double kSignGuard = 1e-12;

// The exact fallback enumerates every quadruple against every point, O(n^5).
// Measured on the 100-point bundled sphere it is a few seconds; the cap keeps a
// degenerate call from running for minutes. Above it the build refuses.
constexpr int kExactFallbackMaxPoints = 128;

// The cap actually applied. A function-local static only so that the native
// tests can lower it to reach the refusal branch without a 129-point cloud
// that is hard to keep degenerate; nothing in the library writes it.
inline int& exact_fallback_max_points() {
  static int value = kExactFallbackMaxPoints;
  return value;
}

// Thrown by the level sweep when its lifted weighted Delaunay reports a site
// redundant. The message is the site summary only; the caller decides what the
// redundancy means (see kfold_cover_complex_3d).
struct LevelSweepHiddenSite : std::runtime_error {
  using std::runtime_error::runtime_error;
};

//---------------------------------------------------------------------------
// Flat sorted key tables. A rhomboid (A_in, A_on) with |A_on| = m is stored as
// `in_cap` slots holding A_in ascending and padded with -1, followed by the m
// entries of A_on ascending. Point indices are non-negative, so lexicographic
// order on the fixed-width record is a total order and equal records compare
// equal. This is the same "sorted array + binary search" layout the alpha
// complex uses, and it keeps millions of rhomboids in a couple of contiguous
// buffers.
//---------------------------------------------------------------------------

inline void sort_unique_keys(std::vector<int>& data, int stride) {
  if (stride <= 0 || data.empty()) return;
  const std::size_t count = data.size() / std::size_t(stride);
  std::vector<std::size_t> order(count);
  std::iota(order.begin(), order.end(), std::size_t(0));
  const int* base = data.data();
  const std::size_t s = std::size_t(stride);
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
    return std::lexicographical_compare(base + a * s, base + a * s + s,
                                        base + b * s, base + b * s + s);
  });
  std::vector<int> out;
  out.reserve(data.size());
  for (std::size_t i = 0; i < count; ++i) {
    const int* p = base + order[i] * s;
    if (!out.empty() &&
        std::equal(p, p + s, out.data() + (out.size() - s))) {
      continue;
    }
    out.insert(out.end(), p, p + s);
  }
  data.swap(out);
}

inline std::ptrdiff_t find_key(const std::vector<int>& data, int stride,
                               const int* key) {
  if (stride <= 0 || data.empty()) return -1;
  const std::size_t s = std::size_t(stride);
  std::size_t lo = 0, hi = data.size() / s;
  while (lo < hi) {
    const std::size_t mid = lo + (hi - lo) / 2;
    const int* p = data.data() + mid * s;
    if (std::lexicographical_compare(p, p + s, key, key + s)) {
      lo = mid + 1;
    } else {
      hi = mid;
    }
  }
  if (lo < data.size() / s) {
    const int* p = data.data() + lo * s;
    if (std::equal(p, p + s, key)) return std::ptrdiff_t(lo);
  }
  return -1;
}

//---------------------------------------------------------------------------
// The A_I side test for |A_on| = 4 (see DEGENERACY POLICY, point 2).
//
// With u_i = q_i - q0, w1 = u2 x u3, w2 = u3 x u1, w3 = u1 x u2, n = w1+w2+w3
// and det = <u1, w1>, the circumcentre of the four points is
// c = (1/(2 det)) sum_i |u_i|^2 w_i, and the plane through q1,q2,q3 has normal
// n with value -det at q0 and <c,n> - det at c. Same side therefore means
//
//     2 det^2 - G > 0,      G = sum_i |u_i|^2 <w_i, n>,
//
// a homogeneous degree-6 polynomial in the coordinate differences. (Verified
// against a direct circumsphere computation on 2e4 random quadruples.)
//---------------------------------------------------------------------------

inline void cross3(const double* a, const double* b, double* out) {
  out[0] = a[1] * b[2] - a[2] * b[1];
  out[1] = a[2] * b[0] - a[0] * b[2];
  out[2] = a[0] * b[1] - a[1] * b[0];
}

inline double dot3(const double* a, const double* b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

// Returns 2*det^2 - G in `value` and the sum of the magnitudes of the terms in
// `scale`, so the caller can decide whether the sign is trustworthy.
inline void circumcentre_side_value(const double* q0, const double* q1,
                                    const double* q2, const double* q3,
                                    double& value, double& scale) {
  double u[3][3];
  for (int d = 0; d < 3; ++d) {
    u[0][d] = q1[d] - q0[d];
    u[1][d] = q2[d] - q0[d];
    u[2][d] = q3[d] - q0[d];
  }
  double w[3][3];
  cross3(u[1], u[2], w[0]);
  cross3(u[2], u[0], w[1]);
  cross3(u[0], u[1], w[2]);
  double n[3];
  for (int d = 0; d < 3; ++d) n[d] = w[0][d] + w[1][d] + w[2][d];
  const double det = dot3(u[0], w[0]);
  double g = 0, mag = 0;
  for (int i = 0; i < 3; ++i) {
    const double t = dot3(u[i], u[i]) * dot3(w[i], n);
    g += t;
    mag += std::fabs(t);
  }
  value = 2.0 * det * det - g;
  scale = 2.0 * det * det + mag;
}

// Sign of (b - a) . (c - a), i.e. "is the angle at a acute". Used for the
// |A_on| = 3 case of the A_I test: a lies outside the circumsphere of {b, c}
// (their diametral ball) exactly when that angle is acute. -1, 0 or 1.
//
// NOTE: deliberately not Geogram's PCK::dot_3d: in the PSM this package
// vendored until 2026-10-15 that entry point filtered with det_3d_filter(),
// which evaluates the 3x3 determinant |p0 p1 p2| rather than the dot product
// of differences, so it returned the wrong sign whenever the filter
// succeeded.
inline int dot_diff_sign(const double* a, const double* b,
                         const double* c) {
  double sum = 0, mag = 0;
  for (int d = 0; d < 3; ++d) {
    const double t = (b[d] - a[d]) * (c[d] - a[d]);
    sum += t;
    mag += std::fabs(t);
  }
  if (std::fabs(sum) > 1e-12 * mag) {
    return sum > 0 ? 1 : -1;
  }
  return int(tda_dot_diff_sign(a, b, c));
}

// The exact sign (-1, 0 or 1) of the expression of circumcentre_side_value,
// in exact expansion arithmetic.
inline int circumcentre_side_sign_exact(const double* q0, const double* q1,
                                        const double* q2,
                                        const double* q3) {
  return int(tda_circumcentre_side_sign(q0, q1, q2, q3));
}

//---------------------------------------------------------------------------
// Small sorted-set helpers on ascending vectors of point indices.
//---------------------------------------------------------------------------

inline std::vector<int> set_intersect(const std::vector<int>& a,
                                      const std::vector<int>& b) {
  std::vector<int> out;
  out.reserve(std::min(a.size(), b.size()));
  std::set_intersection(a.begin(), a.end(), b.begin(), b.end(),
                        std::back_inserter(out));
  return out;
}

inline std::vector<int> set_union(const std::vector<int>& a,
                                  const std::vector<int>& b) {
  std::vector<int> out;
  out.reserve(a.size() + b.size());
  std::set_union(a.begin(), a.end(), b.begin(), b.end(),
                 std::back_inserter(out));
  return out;
}

inline std::vector<int> set_insert(const std::vector<int>& a, int x) {
  std::vector<int> out(a);
  out.insert(std::upper_bound(out.begin(), out.end(), x), x);
  return out;
}

//---------------------------------------------------------------------------
// A 4-rhomboid, the unit both construction paths hand to the shared builder.
//---------------------------------------------------------------------------

struct TopRhomboid {
  std::vector<int> in;        // A_in, ascending
  std::array<int, 4> on{};    // A_on, ascending
};

// Level-by-level construction of the vertex sets and the 4-rhomboids
// (EO'20 Algorithm 1). `pts` holds centred xyz, 3 per point.
inline std::vector<TopRhomboid> discover_top_rhomboids_by_levels(
    const std::vector<double>& pts, int n, int k,
    KFoldDiagnostics& diag) {
  std::vector<TopRhomboid> tops;
  // level_sets[j] holds the j-subsets of level j as a flat sorted array of
  // stride j (1-based indexing; slot 0 unused).
  std::vector<std::vector<int>> level_sets(std::size_t(k) + 1);
  level_sets[1].resize(std::size_t(n));
  std::iota(level_sets[1].begin(), level_sets[1].end(), 0);

  std::vector<double> lifted;
  std::vector<std::vector<int>> verts;
  for (int j = 1; j <= k; ++j) {
    std::vector<int>& flat = level_sets[std::size_t(j)];
    sort_unique_keys(flat, j);
    const std::size_t count = flat.size() / std::size_t(j);
    if (count < 4) {
      throw std::invalid_argument(
          "kfold_cover_complex_3d: the order-" + std::to_string(j) +
          " Delaunay mosaic has only " + std::to_string(count) +
          " vertices; k is too large for this point set");
    }
    verts.assign(count, {});
    for (std::size_t i = 0; i < count; ++i) {
      verts[i].assign(flat.begin() + std::ptrdiff_t(i * std::size_t(j)),
                      flat.begin() + std::ptrdiff_t((i + 1) * std::size_t(j)));
    }

    // loc(v) and wt(v), EO'20 Algorithm 1 lines 18-22.
    lifted.assign(4 * count, 0.0);
    for (std::size_t i = 0; i < count; ++i) {
      double centre[3] = {0, 0, 0};
      double sum_sq = 0;
      for (const int a : verts[i]) {
        for (int d = 0; d < 3; ++d) centre[d] += pts[3 * std::size_t(a) + std::size_t(d)];
        for (int d = 0; d < 3; ++d) {
          const double c = pts[3 * std::size_t(a) + std::size_t(d)];
          sum_sq += c * c;
        }
      }
      for (int d = 0; d < 3; ++d) centre[d] /= double(j);
      sum_sq /= double(j);
      double loc_sq = 0;
      for (int d = 0; d < 3; ++d) loc_sq += centre[d] * centre[d];
      lifted[4 * i] = centre[0];
      lifted[4 * i + 1] = centre[1];
      lifted[4 * i + 2] = centre[2];
      lifted[4 * i + 3] = loc_sq - sum_sq;  // <= 0
    }

    const RegularTriangulation3D rt = regular_triangulation_3d_real_weights(lifted);
    std::size_t first_hidden = count;
    for (std::size_t i = 0; i < rt.is_hidden.size(); ++i) {
      if (!rt.is_hidden[i]) continue;
      ++diag.hidden_level_vertices;
      first_hidden = std::min(first_hidden, i);
    }
    if (diag.hidden_level_vertices > 0) {
      // Every vertex of Del_j has a non-empty order-j Voronoi domain, hence a
      // non-empty power cell in this lifted triangulation, so a hidden site
      // means the sweep's picture of Del_j is wrong: either the input has
      // exactly cospherical points (an exact rectangle gives its two diagonals
      // the same loc and wt at j = 2, one of them silently vanishes and the
      // cells that should carry it would be mislabelled), or the cloud is so
      // close to a common sphere that the order-j cells are below what the
      // double-precision lifted sites resolve and a candidate that is not a
      // vertex slipped in (whether the triangulation then hides it depends on
      // the last bit of the lifted coordinates: a FMA-contracting native build and the
      // WASM build disagree). The sweep cannot tell these apart, and it must
      // not continue on a wrong Del_j, so it stops; kfold_cover_complex_3d
      // decides with exact predicates.
      std::string subset;
      for (const int a : verts[first_hidden]) {
        subset += (subset.empty() ? "" : ",") + std::to_string(a);
      }
      throw LevelSweepHiddenSite(
          std::to_string(diag.hidden_level_vertices) + " of " +
          std::to_string(count) + " order-" + std::to_string(j) +
          " sites are redundant in the lifted weighted Delaunay (first: {" +
          subset + "})");
    }
    if (rt.tets.empty()) {
      throw std::invalid_argument(
          "kfold_cover_complex_3d: the order-" + std::to_string(j) +
          " mosaic produced no cells (degenerate input?)");
    }

    for (const auto& tet : rt.tets) {
      // EO'20 Lemma 3: first generation iff the four j-subsets meet in j-1
      // points. EO'20 Lemma 2 then gives A_in and A_on.
      std::vector<int> inter = verts[std::size_t(tet[0])];
      for (int t = 1; t < 4 && !inter.empty(); ++t) {
        inter = set_intersect(inter, verts[std::size_t(tet[t])]);
      }
      if (int(inter.size()) != j - 1) continue;
      std::vector<int> uni = verts[std::size_t(tet[0])];
      for (int t = 1; t < 4; ++t) uni = set_union(uni, verts[std::size_t(tet[t])]);
      std::vector<int> on;
      std::set_difference(uni.begin(), uni.end(), inter.begin(), inter.end(),
                          std::back_inserter(on));
      if (on.size() != 4) continue;  // cannot happen for distinct vertices

      // Keep the rhomboid if its depth-k slice is non-empty.
      if (j - 1 <= k - 1 && j - 1 + 4 >= k) {
        TopRhomboid rho;
        rho.in = inter;
        for (int t = 0; t < 4; ++t) rho.on[std::size_t(t)] = on[std::size_t(t)];
        tops.push_back(std::move(rho));
      }
      // Feed the generation-2 and generation-3 slices forward: their vertices
      // belong to Del_{j+g-1} and, by EO'20 Theorem 5, this discovers every
      // vertex of every later level.
      for (int g = 2; g <= 3; ++g) {
        const int target = j + g - 1;
        if (target > k) continue;
        std::vector<int>& sink = level_sets[std::size_t(target)];
        for (int mask = 1; mask < 16; ++mask) {
          int bits = 0;
          for (int b = 0; b < 4; ++b) bits += (mask >> b) & 1;
          if (bits != g) continue;
          std::vector<int> q = inter;
          for (int b = 0; b < 4; ++b) {
            if ((mask >> b) & 1) q = set_insert(q, on[std::size_t(b)]);
          }
          sink.insert(sink.end(), q.begin(), q.end());
        }
      }
    }
  }
  diag.num_top_rhomboids = tops.size();
  return tops;
}

// Brute force over all quadruples: a quadruple is a 4-rhomboid with A_in equal
// to the set of points strictly inside its circumsphere. Exact in-sphere signs
// (symbolic perturbation, Geogram's convention: the Rust core's
// in_sphere_3d_sos) make this an independent oracle for the level-by-level
// path at small n. O(n^4 * n); intended for n <= ~60.
//
// With `exactly_degenerate` non-null the in-sphere sign is taken WITHOUT the
// symbolic perturbation (side4_3d, exact; its sign is the negation of
// in_sphere_3d's) and the enumeration stops at the first exact zero, setting
// `*exactly_degenerate`: a zero means five exactly cospherical points, so the
// order-k mosaic is not unique. Without it, ties are resolved by SOS and the
// function is the oracle the tests compare against.
inline std::vector<TopRhomboid> discover_top_rhomboids_brute_force(
    const std::vector<double>& pts, int n, int k,
    bool* exactly_degenerate = nullptr) {
  std::vector<TopRhomboid> tops;
  const auto p = [&pts](int i) { return pts.data() + 3 * std::size_t(i); };
  for (int a = 0; a < n; ++a) {
    for (int b = a + 1; b < n; ++b) {
      for (int c = b + 1; c < n; ++c) {
        for (int d = c + 1; d < n; ++d) {
          int q[4] = {a, b, c, d};
          const int o = tda_orient3d(p(q[0]), p(q[1]), p(q[2]), p(q[3]));
          if (o == 0) continue;  // coplanar: no circumsphere
          if (o < 0) std::swap(q[0], q[1]);
          std::vector<int> in;
          for (int x = 0; x < n; ++x) {
            if (x == a || x == b || x == c || x == d) continue;
            bool inside;
            if (exactly_degenerate != nullptr) {
              const int side = tda_side4_3d(p(q[0]), p(q[1]), p(q[2]), p(q[3]), p(x));
              if (side == 0) {
                *exactly_degenerate = true;
                return {};
              }
              inside = side < 0;
            } else {
              // Geogram ordered the perturbation by address: the index.
              inside = tda_in_sphere_3d_sos(p(q[0]), p(q[1]), p(q[2]), p(q[3]), p(x), std::uint32_t(q[0]),
                                            std::uint32_t(q[1]), std::uint32_t(q[2]), std::uint32_t(q[3]),
                                            std::uint32_t(x)) > 0;
            }
            if (inside) {
              in.push_back(x);
              if (int(in.size()) > k - 1) break;
            }
          }
          const int m = int(in.size());
          if (m > k - 1 || m + 4 < k) continue;
          TopRhomboid rho;
          rho.in = std::move(in);
          rho.on = {a, b, c, d};
          tops.push_back(std::move(rho));
        }
      }
    }
  }
  return tops;
}

//---------------------------------------------------------------------------
// Shared builder: rhomboid face poset -> radii -> simplices.
//---------------------------------------------------------------------------

inline KFoldCoverComplex build_from_top_rhomboids(
    const std::vector<double>& pts, int n, int k,
    const std::vector<TopRhomboid>& tops, double max_squared_radius,
    int max_simplex_dim, KFoldDiagnostics diag) {
  const int in_cap = k;  // |A_in| <= k for every rhomboid we keep

  // Scale-aware bound on squared radii (see DEGENERACY POLICY).
  double lo[3] = {pts[0], pts[1], pts[2]}, hi[3] = {pts[0], pts[1], pts[2]};
  for (int i = 1; i < n; ++i) {
    for (int d = 0; d < 3; ++d) {
      lo[d] = std::min(lo[d], pts[3 * std::size_t(i) + std::size_t(d)]);
      hi[d] = std::max(hi[d], pts[3 * std::size_t(i) + std::size_t(d)]);
    }
  }
  double diameter_sq = 0;
  for (int d = 0; d < 3; ++d) diameter_sq += (hi[d] - lo[d]) * (hi[d] - lo[d]);
  const double radius_bound =
      diameter_sq > 0 ? kRadiusBoundFactor * diameter_sq
                      : std::numeric_limits<double>::infinity();
  diag.squared_radius_bound = radius_bound;
  diag.k = k;
  diag.num_points = std::size_t(n);

  // --- rhomboid tables, one per |A_on| ------------------------------------
  // A rhomboid is kept iff its depth-k slice is non-empty and it can matter
  // for Del_k: |A_in| <= k-1 and |A_in| + m >= k for m >= 1, and |A_in| == k
  // for m == 0 (the mosaic vertices).
  const auto keep = [k](std::size_t in_size, int m) {
    if (m == 0) return int(in_size) == k;
    return int(in_size) <= k - 1 && int(in_size) + m >= k;
  };
  const auto stride_of = [in_cap](int m) { return in_cap + m; };
  const auto write_key = [in_cap](std::vector<int>& out, const int* in_set,
                                  std::size_t in_size, const int* on_set,
                                  int m) {
    for (std::size_t i = 0; i < std::size_t(in_cap); ++i) {
      out.push_back(i < in_size ? in_set[i] : -1);
    }
    for (int i = 0; i < m; ++i) out.push_back(on_set[i]);
  };

  std::vector<int> keys[5];
  for (const TopRhomboid& rho : tops) {
    if (!keep(rho.in.size(), 4)) continue;
    write_key(keys[4], rho.in.data(), rho.in.size(), rho.on.data(), 4);
  }
  sort_unique_keys(keys[4], stride_of(4));

  // Facets of a rhomboid: move one point of A_on either into A_in or out.
  std::vector<int> scratch_in, scratch_on;
  for (int m = 3; m >= 0; --m) {
    const int parent_stride = stride_of(m + 1);
    const std::size_t parent_count =
        keys[m + 1].size() / std::size_t(parent_stride);
    for (std::size_t i = 0; i < parent_count; ++i) {
      const int* rec = keys[m + 1].data() + i * std::size_t(parent_stride);
      std::size_t in_size = 0;
      while (in_size < std::size_t(in_cap) && rec[in_size] >= 0) ++in_size;
      const int* on = rec + in_cap;
      for (int drop = 0; drop <= m; ++drop) {
        scratch_on.clear();
        for (int t = 0; t <= m; ++t) {
          if (t != drop) scratch_on.push_back(on[t]);
        }
        // (a) the dropped point moves out of the sphere: A_in unchanged.
        if (keep(in_size, m)) {
          write_key(keys[m], rec, in_size, scratch_on.data(), m);
        }
        // (b) the dropped point moves inside the sphere: A_in grows.
        if (keep(in_size + 1, m) && int(in_size) + 1 <= in_cap) {
          scratch_in.assign(rec, rec + in_size);
          scratch_in.insert(
              std::upper_bound(scratch_in.begin(), scratch_in.end(), on[drop]),
              on[drop]);
          write_key(keys[m], scratch_in.data(), scratch_in.size(),
                    scratch_on.data(), m);
        }
      }
    }
    sort_unique_keys(keys[m], stride_of(m));
  }

  // --- interval sweep, decreasing dimension -------------------------------
  constexpr double kUnassigned = std::numeric_limits<double>::quiet_NaN();
  std::vector<double> value[5];
  for (int m = 0; m <= 4; ++m) {
    value[m].assign(keys[m].size() / std::size_t(std::max(stride_of(m), 1)),
                    kUnassigned);
  }

  std::vector<rs::WeightedPoint> wps;
  std::vector<int> member_in;
  std::vector<int> member_on;
  std::vector<int> member_key;
  for (int m = 4; m >= 1; --m) {
    const int stride = stride_of(m);
    const std::size_t count = keys[m].size() / std::size_t(stride);
    for (std::size_t i = 0; i < count; ++i) {
      if (!std::isnan(value[m][i])) continue;  // already inside an interval
      const int* rec = keys[m].data() + i * std::size_t(stride);
      std::size_t in_size = 0;
      while (in_size < std::size_t(in_cap) && rec[in_size] >= 0) ++in_size;
      const int* on = rec + in_cap;

      if (m == 1 && in_size > 0) {
        // The smallest sphere through one point that encloses a non-empty
        // A_in must touch A_in, so such a rhomboid can never be an interval
        // maximum. Reaching here means the face poset was incomplete.
        ++diag.interval_anomalies;
        continue;
      }

      // R^2 of an interval maximum is the squared circumradius of A_on
      // (EO'20 Lemma 7 proof).
      wps.clear();
      for (int t = 0; t < m; ++t) {
        wps.push_back(rs::WeightedPoint{{pts[3 * std::size_t(on[t])],
                                     pts[3 * std::size_t(on[t]) + 1],
                                     pts[3 * std::size_t(on[t]) + 2]},
                                    0.0});
      }
      const rs::Ball ball = rs::power_sphere(wps);
      double r2 = std::max(ball.r2, 0.0);
      // Cells beyond the scale-aware bound are counted where they are emitted,
      // not here: one interval maximum over the bound hands +infinity to its
      // whole interval, so counting here would report a fraction of the cells
      // that actually come out non-finite.
      if (!(r2 <= radius_bound)) r2 = std::numeric_limits<double>::infinity();
      value[m][i] = r2;

      // A_I: the points of A_on that carry an inclusion constraint.
      int a_i_mask = 0;
      if (m <= 2) {
        a_i_mask = (1 << m) - 1;
      } else if (m == 3) {
        for (int t = 0; t < 3; ++t) {
          const double* pa = pts.data() + 3 * std::size_t(on[t]);
          const double* pb = pts.data() + 3 * std::size_t(on[(t + 1) % 3]);
          const double* pc = pts.data() + 3 * std::size_t(on[(t + 2) % 3]);
          if (dot_diff_sign(pa, pb, pc) >= 0) a_i_mask |= 1 << t;
        }
      } else {
        for (int t = 0; t < 4; ++t) {
          const double* q[4];
          q[0] = pts.data() + 3 * std::size_t(on[t]);
          int w = 1;
          for (int s = 0; s < 4; ++s) {
            if (s != t) q[w++] = pts.data() + 3 * std::size_t(on[s]);
          }
          double v = 0, sc = 0;
          circumcentre_side_value(q[0], q[1], q[2], q[3], v, sc);
          bool inside;
          if (std::fabs(v) > kSignGuard * sc) {
            inside = v > 0;
          } else {
            ++diag.exact_sign_fallbacks;
            inside = circumcentre_side_sign_exact(q[0], q[1], q[2], q[3]) >= 0;
          }
          if (inside) a_i_mask |= 1 << t;
        }
      }

      // Assign r2 to the whole interval [A_in cup A_I, rho]: members are
      // (A_in cup B, (A_I \ B) cup E) with B subset A_I, E subset A_on \ A_I.
      const int rest_mask = ((1 << m) - 1) & ~a_i_mask;
      for (int b_mask = a_i_mask;; b_mask = (b_mask - 1) & a_i_mask) {
        for (int e_mask = rest_mask;; e_mask = (e_mask - 1) & rest_mask) {
          member_in.assign(rec, rec + in_size);
          member_on.clear();
          for (int t = 0; t < m; ++t) {
            if ((b_mask >> t) & 1) {
              member_in.insert(std::upper_bound(member_in.begin(),
                                                member_in.end(), on[t]),
                               on[t]);
            } else if (((a_i_mask >> t) & 1) || ((e_mask >> t) & 1)) {
              member_on.push_back(on[t]);
            }
          }
          const int mm = int(member_on.size());
          if (keep(member_in.size(), mm) && int(member_in.size()) <= in_cap) {
            member_key.clear();
            write_key(member_key, member_in.data(), member_in.size(),
                      member_on.data(), mm);
            const std::ptrdiff_t at =
                find_key(keys[mm], stride_of(mm), member_key.data());
            if (at >= 0 && std::isnan(value[mm][std::size_t(at)])) {
              value[mm][std::size_t(at)] = r2;
            }
          }
          if (e_mask == 0) break;
        }
        if (b_mask == 0) break;
      }
    }
  }

  // Unassigned rhomboids are an anomaly (they cannot occur in general
  // position). Fall back to the smallest value among their cofaces, which is
  // the tightest bound available locally, and report the count.
  {
    std::size_t missing = 0;
    for (int m = 0; m <= 4; ++m) {
      for (const double v : value[m]) {
        if (std::isnan(v)) ++missing;
      }
    }
    if (missing > 0) {
      diag.interval_anomalies += missing;
      for (int m = 4; m >= 1; --m) {
        const int stride = stride_of(m);
        const std::size_t count = keys[m].size() / std::size_t(stride);
        for (std::size_t i = 0; i < count; ++i) {
          const double v = value[m][i];
          if (std::isnan(v)) continue;
          const int* rec = keys[m].data() + i * std::size_t(stride);
          std::size_t in_size = 0;
          while (in_size < std::size_t(in_cap) && rec[in_size] >= 0) ++in_size;
          const int* on = rec + in_cap;
          for (int drop = 0; drop < m; ++drop) {
            scratch_on.clear();
            for (int t = 0; t < m; ++t) {
              if (t != drop) scratch_on.push_back(on[t]);
            }
            for (int variant = 0; variant < 2; ++variant) {
              scratch_in.assign(rec, rec + in_size);
              if (variant == 1) {
                scratch_in.insert(std::upper_bound(scratch_in.begin(),
                                                   scratch_in.end(), on[drop]),
                                  on[drop]);
              }
              if (!keep(scratch_in.size(), m - 1)) continue;
              member_key.clear();
              write_key(member_key, scratch_in.data(), scratch_in.size(),
                        scratch_on.data(), m - 1);
              const std::ptrdiff_t at =
                  find_key(keys[m - 1], stride_of(m - 1), member_key.data());
              if (at < 0) continue;
              double& target = value[m - 1][std::size_t(at)];
              if (std::isnan(target) || v < target) target = v;
            }
          }
        }
      }
      for (int m = 0; m <= 4; ++m) {
        for (double& v : value[m]) {
          if (std::isnan(v)) v = std::numeric_limits<double>::infinity();
        }
      }
    }
  }

  // --- monotonicity repair (ascending, rounding-safe) ---------------------
  for (int m = 1; m <= 4; ++m) {
    const int stride = stride_of(m);
    const std::size_t count = keys[m].size() / std::size_t(stride);
    for (std::size_t i = 0; i < count; ++i) {
      const int* rec = keys[m].data() + i * std::size_t(stride);
      std::size_t in_size = 0;
      while (in_size < std::size_t(in_cap) && rec[in_size] >= 0) ++in_size;
      const int* on = rec + in_cap;
      for (int drop = 0; drop < m; ++drop) {
        scratch_on.clear();
        for (int t = 0; t < m; ++t) {
          if (t != drop) scratch_on.push_back(on[t]);
        }
        for (int variant = 0; variant < 2; ++variant) {
          scratch_in.assign(rec, rec + in_size);
          if (variant == 1) {
            scratch_in.insert(
                std::upper_bound(scratch_in.begin(), scratch_in.end(), on[drop]),
                on[drop]);
          }
          if (!keep(scratch_in.size(), m - 1)) continue;
          member_key.clear();
          write_key(member_key, scratch_in.data(), scratch_in.size(),
                    scratch_on.data(), m - 1);
          const std::ptrdiff_t at =
              find_key(keys[m - 1], stride_of(m - 1), member_key.data());
          if (at < 0) continue;
          value[m][i] = std::max(value[m][i], value[m - 1][std::size_t(at)]);
        }
      }
    }
  }

  // --- mosaic vertices ----------------------------------------------------
  KFoldCoverComplex result;
  {
    const int stride = stride_of(0);
    const std::size_t count =
        stride > 0 ? keys[0].size() / std::size_t(stride) : 0;
    result.mosaic_vertices.resize(count);
    for (std::size_t i = 0; i < count; ++i) {
      const int* rec = keys[0].data() + i * std::size_t(stride);
      result.mosaic_vertices[i].assign(rec, rec + stride);
    }
  }
  const auto vertex_id = [&](const std::vector<int>& subset) -> int {
    const std::ptrdiff_t at = find_key(keys[0], stride_of(0), subset.data());
    return at >= 0 ? int(at) : -1;
  };
  diag.num_mosaic_vertices = result.mosaic_vertices.size();

  // --- emit the mosaic cells, splitting octahedra -------------------------
  std::vector<std::pair<std::vector<int>, double>> emitted;
  const auto emit = [&](std::vector<int> verts, double f) {
    if (int(verts.size()) - 1 > max_simplex_dim) return;
    if (!(f <= max_squared_radius)) return;
    std::sort(verts.begin(), verts.end());
    emitted.emplace_back(std::move(verts), f);
  };

  for (std::size_t i = 0; i < result.mosaic_vertices.size(); ++i) {
    if (!std::isfinite(value[0][i])) ++diag.clamped_cells;
    emit({int(i)}, value[0][i]);
  }
  std::size_t cells = result.mosaic_vertices.size();
  diag.mosaic_cells_by_dim[0] = cells;

  std::vector<int> cell_ids;
  for (int m = 2; m <= 4; ++m) {
    const int stride = stride_of(m);
    const std::size_t count = keys[m].size() / std::size_t(stride);
    for (std::size_t i = 0; i < count; ++i) {
      const int* rec = keys[m].data() + i * std::size_t(stride);
      std::size_t in_size = 0;
      while (in_size < std::size_t(in_cap) && rec[in_size] >= 0) ++in_size;
      const int g = k - int(in_size);
      if (g < 1 || g > m - 1) continue;  // vertex slice, already emitted
      const int* on = rec + in_cap;
      ++cells;
      ++diag.mosaic_cells_by_dim[std::size_t(m - 1)];
      const double f = value[m][i];
      if (!std::isfinite(f)) ++diag.clamped_cells;
      // Vertices of the generation-g slice: A_in cup Q, |Q| = g.
      cell_ids.clear();
      std::vector<int> masks;
      bool complete = true;
      for (int mask = 0; mask < (1 << m); ++mask) {
        int bits = 0;
        for (int b = 0; b < m; ++b) bits += (mask >> b) & 1;
        if (bits != g) continue;
        std::vector<int> subset(rec, rec + in_size);
        for (int b = 0; b < m; ++b) {
          if ((mask >> b) & 1) {
            subset.insert(
                std::upper_bound(subset.begin(), subset.end(), on[b]), on[b]);
          }
        }
        const int id = vertex_id(subset);
        if (id < 0) {
          complete = false;
          break;
        }
        cell_ids.push_back(id);
        masks.push_back(mask);
      }
      if (!complete) {
        // A mosaic vertex of this cell is missing from keys[0], so the cell
        // cannot be emitted at all. Emitting the vertices we did find would
        // hand out a lower-dimensional simplex carrying this cell's radius,
        // and the result would no longer be a subdivision of the mosaic.
        ++diag.interval_anomalies;
        continue;
      }
      if (m == 4 && g == 2) {
        // Octahedron: vertices indexed by the 2-subsets of A_on. Split along
        // the diagonal {0,1}-{2,3}; the equator is the 4-cycle
        // {0,2}, {0,3}, {1,3}, {1,2} (two 2-subsets are adjacent iff they
        // meet). See the header note on why homology is unaffected.
        ++diag.num_octahedra;
        const auto id_of = [&](int mask) {
          for (std::size_t t = 0; t < masks.size(); ++t) {
            if (masks[t] == mask) return cell_ids[t];
          }
          return -1;
        };
        // All six 2-subsets are present: `complete` above guarantees it.
        const int d0 = id_of(0b0011), d1 = id_of(0b1100);
        const int eq[4] = {id_of(0b0101), id_of(0b1001), id_of(0b1010),
                           id_of(0b0110)};
        emit({d0, d1}, f);
        for (int t = 0; t < 4; ++t) {
          emit({d0, d1, eq[t]}, f);
          emit({d0, d1, eq[t], eq[(t + 1) % 4]}, f);
        }
      } else {
        emit(cell_ids, f);
      }
    }
  }
  diag.num_mosaic_cells = cells;

  // --- deduplicate (min filtration) and sort ------------------------------
  std::sort(emitted.begin(), emitted.end(),
            [](const std::pair<std::vector<int>, double>& a,
               const std::pair<std::vector<int>, double>& b) {
              if (a.first.size() != b.first.size()) {
                return a.first.size() < b.first.size();
              }
              if (a.first != b.first) return a.first < b.first;
              return a.second < b.second;
            });
  result.simplices.reserve(emitted.size());
  for (auto& e : emitted) {
    if (!result.simplices.empty() &&
        result.simplices.back().vertices == e.first) {
      ++diag.duplicate_simplices;
      result.simplices.back().filtration =
          std::min(result.simplices.back().filtration, e.second);
      continue;
    }
    KFoldSimplex s;
    s.vertices = std::move(e.first);
    s.filtration = e.second;
    result.simplices.push_back(std::move(s));
  }

  result.diagnostics = diag;
  return result;
}

// Centre the cloud (everything downstream is translation invariant) and reject
// input that is not genuinely 3-dimensional.
inline std::vector<double> prepare_points(const std::vector<double>& coords,
                                          int& n) {
  if (coords.empty() || coords.size() % 3 != 0) {
    throw std::invalid_argument(
        "kfold_cover_complex_3d: coords must be a non-empty [x,y,z] per point "
        "array");
  }
  n = int(coords.size() / 3);
  double centre[3] = {0, 0, 0};
  for (int i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) centre[d] += coords[3 * std::size_t(i) + std::size_t(d)];
  }
  for (int d = 0; d < 3; ++d) centre[d] /= double(n);
  std::vector<double> pts(coords.size());
  for (int i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) {
      pts[3 * std::size_t(i) + std::size_t(d)] =
          coords[3 * std::size_t(i) + std::size_t(d)] - centre[d];
    }
  }

  // The exact signs below (orientation, in-sphere, side tests) are exact
  // only on points within their range (rust/tda-core/src/triangulation/
  // exact.rs, check_exact_range); refuse the rest rather than answer.
  {
    TdaCells r = tda_exact_signs_check_range(pts.data(), pts.size());
    if (r.status != 0) {
      const std::string message(r.error, r.error_len);
      tda_cells_free(&r);
      throw std::invalid_argument("kfold_cover_complex_3d: " + message);
    }
    tda_cells_free(&r);
  }

  // Affine rank check, mirroring the alpha path's relative tolerance.
  const auto residual = [&](const double* e1, const double* e2,
                            std::size_t& arg) {
    double best = 0;
    arg = std::size_t(n);
    for (int i = 0; i < n; ++i) {
      double q[3] = {pts[3 * std::size_t(i)], pts[3 * std::size_t(i) + 1],
                     pts[3 * std::size_t(i) + 2]};
      if (e1) {
        const double p = q[0] * e1[0] + q[1] * e1[1] + q[2] * e1[2];
        for (int d = 0; d < 3; ++d) q[d] -= p * e1[d];
      }
      if (e2) {
        const double p = q[0] * e2[0] + q[1] * e2[1] + q[2] * e2[2];
        for (int d = 0; d < 3; ++d) q[d] -= p * e2[d];
      }
      const double norm2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
      if (norm2 > best) {
        best = norm2;
        arg = std::size_t(i);
      }
    }
    return best;
  };
  std::size_t arg = 0;
  const double extent2 = residual(nullptr, nullptr, arg);
  const double tol2 = 1e-22 * extent2;
  int rank = 0;
  double e1[3] = {0, 0, 0}, e2[3] = {0, 0, 0};
  if (extent2 > 0) {
    rank = 1;
    double norm = std::sqrt(extent2);
    for (int d = 0; d < 3; ++d) e1[d] = pts[3 * arg + std::size_t(d)] / norm;
    if (residual(e1, nullptr, arg) > tol2) {
      rank = 2;
      double q[3] = {pts[3 * arg], pts[3 * arg + 1], pts[3 * arg + 2]};
      const double p = q[0] * e1[0] + q[1] * e1[1] + q[2] * e1[2];
      for (int d = 0; d < 3; ++d) q[d] -= p * e1[d];
      norm = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
      for (int d = 0; d < 3; ++d) e2[d] = q[d] / norm;
      if (residual(e1, e2, arg) > tol2) rank = 3;
    }
  }
  if (rank < 3) {
    throw std::invalid_argument(
        "kfold_cover_complex_3d: input must have full 3D affine rank (got rank " +
        std::to_string(rank) +
        "); the order-k Delaunay mosaic is implemented for 3D only");
  }

  // Coincident points. Full affine rank does not exclude them, and they are
  // not a harmless duplicate here: a repeated site makes the order-1 weighted
  // Delaunay hide one copy, and every k-subset containing either copy has the
  // same lifted position, so the level sweep would label first-generation
  // cells with whichever copy survived and silently return the wrong mosaic.
  // Reject instead, which is also what the documented policy promises.
  {
    std::vector<int> order(static_cast<std::size_t>(n));
    std::iota(order.begin(), order.end(), 0);
    const double* base = pts.data();
    std::sort(order.begin(), order.end(), [base](int a, int b) {
      return std::lexicographical_compare(base + 3 * std::size_t(a),
                                          base + 3 * std::size_t(a) + 3,
                                          base + 3 * std::size_t(b),
                                          base + 3 * std::size_t(b) + 3);
    });
    for (std::size_t i = 1; i < order.size(); ++i) {
      const double* a = base + 3 * std::size_t(order[i - 1]);
      const double* b = base + 3 * std::size_t(order[i]);
      if (std::equal(a, a + 3, b)) {
        const int lo = std::min(order[i - 1], order[i]);
        const int hi = std::max(order[i - 1], order[i]);
        throw std::invalid_argument(
            "kfold_cover_complex_3d: input must not contain coincident points; "
            "points " +
            std::to_string(lo) + " and " + std::to_string(hi) +
            " are identical. The order-k mosaic construction assumes distinct "
            "sites (a repeated site has an empty order-1 power cell and would "
            "silently mislabel the mosaic)");
      }
    }
  }
  return pts;
}

inline void validate_k(int k, int n) {
  if (k < 1) {
    throw std::invalid_argument("kfold_cover_complex_3d: k must be >= 1, got " +
                                std::to_string(k));
  }
  // Written as k > n - 3 rather than k + 3 > n so that a large k cannot
  // overflow int (n >= 1 here, so n - 3 does not underflow past INT_MIN).
  if (k > n - 3) {
    throw std::invalid_argument(
        "kfold_cover_complex_3d: need at least k+3 points to build the order-k "
        "mosaic in 3D (k=" +
        std::to_string(k) + ", n=" + std::to_string(n) + ")");
  }
}

}  // namespace detail_kfold

// Order-k Delaunay mosaic filtered by the squared radius function: the exact
// nerve of the k-fold cover of Euclidean balls (EO'18 Almost Nerve lemma).
//
// coords              flat [x, y, z] per point, unweighted.
// k                   cover multiplicity, k >= 1 (k = 1 is the alpha complex).
// max_squared_radius  drop simplices born after this value (default: keep all).
// max_simplex_dim     cap the emitted dimension (the mosaic is 3-dimensional).
inline KFoldCoverComplex kfold_cover_complex_3d(
    const std::vector<double>& coords, int k,
    double max_squared_radius = std::numeric_limits<double>::infinity(),
    int max_simplex_dim = 3) {
  int n = 0;
  const std::vector<double> pts = detail_kfold::prepare_points(coords, n);
  detail_kfold::validate_k(k, n);
  KFoldDiagnostics diag;
  std::vector<detail_kfold::TopRhomboid> tops;
  try {
    tops = detail_kfold::discover_top_rhomboids_by_levels(pts, n, k, diag);
  } catch (const detail_kfold::LevelSweepHiddenSite& hidden) {
    // The sweep stopped because its lifted Delaunay lost a site. Decide with
    // exact predicates on the input points (no lifting), which are
    // independent of the last bit of any lifted coordinate.
    const std::string why(hidden.what());
    if (n > detail_kfold::exact_fallback_max_points()) {
      throw std::invalid_argument(
          "kfold_cover_complex_3d: the level sweep cannot certify the mosaic: " +
          why + ". The cloud is cospherical to within double precision (or "
          "exactly), so the lifted sites cannot resolve the order-k cells, and "
          "the exact fallback enumeration is limited to " +
          std::to_string(detail_kfold::exact_fallback_max_points()) +
          " points (got " + std::to_string(n) +
          "); perturb the points or use a smaller subset");
    }
    bool exactly_degenerate = false;
    tops = detail_kfold::discover_top_rhomboids_brute_force(
        pts, n, k, &exactly_degenerate);
    if (exactly_degenerate) {
      throw std::invalid_argument(
          "kfold_cover_complex_3d: degenerate input: " + why +
          ". The input contains exactly cospherical points (an exact zero "
          "in-sphere sign), so the order-" + std::to_string(k) +
          " mosaic is not unique; perturb the points (the flagship lattice "
          "inputs are jittered for exactly this reason)");
    }
    diag.used_exact_fallback = true;
    diag.num_top_rhomboids = tops.size();
  }
  return detail_kfold::build_from_top_rhomboids(pts, n, k, tops,
                                                max_squared_radius,
                                                max_simplex_dim, diag);
}

// Same output, built by exhaustive enumeration of quadruples with exact
// in-sphere signs. Independent of the level-by-level vertex discovery, so it
// cross-validates it; O(n^5) worst case, meant for n <= ~60.
inline KFoldCoverComplex kfold_cover_complex_3d_brute_force(
    const std::vector<double>& coords, int k,
    double max_squared_radius = std::numeric_limits<double>::infinity(),
    int max_simplex_dim = 3) {
  int n = 0;
  const std::vector<double> pts = detail_kfold::prepare_points(coords, n);
  detail_kfold::validate_k(k, n);
  KFoldDiagnostics diag;
  const std::vector<detail_kfold::TopRhomboid> tops =
      detail_kfold::discover_top_rhomboids_brute_force(pts, n, k);
  diag.num_top_rhomboids = tops.size();
  return detail_kfold::build_from_top_rhomboids(pts, n, k, tops,
                                                max_squared_radius,
                                                max_simplex_dim, diag);
}

// Weighted entry point. It exists only to refuse weighted input explicitly:
// EO'20's level-by-level vertex discovery relies on Theorem 5, which does not
// hold for weighted points, so a weighted multicover slice built this way
// would be unproven rather than merely slower.
inline KFoldCoverComplex kfold_cover_complex_3d_weighted(
    const std::vector<double>& coords, int k,
    double max_squared_radius = std::numeric_limits<double>::infinity(),
    int max_simplex_dim = 3) {
  if (coords.empty() || coords.size() % 4 != 0) {
    throw std::invalid_argument(
        "kfold_cover_complex_3d_weighted: coords must be a non-empty "
        "[x,y,z,w] per point array");
  }
  const std::size_t n = coords.size() / 4;
  std::vector<double> unweighted(3 * n);
  for (std::size_t i = 0; i < n; ++i) {
    if (coords[4 * i + 3] != 0.0) {
      throw std::invalid_argument(
          "kfold_cover_complex_3d: weighted points are not supported. The "
          "level-by-level order-k mosaic construction (Edelsbrunner-Osang, "
          "arXiv:2011.03617, Theorem 5) is proven for unweighted points only; "
          "point " +
          std::to_string(i) + " has weight " +
          std::to_string(coords[4 * i + 3]));
    }
    for (int d = 0; d < 3; ++d) unweighted[3 * i + std::size_t(d)] = coords[4 * i + std::size_t(d)];
  }
  return kfold_cover_complex_3d(unweighted, k, max_squared_radius,
                                max_simplex_dim);
}

}  // namespace tdageom
