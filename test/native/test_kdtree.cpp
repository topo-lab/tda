// TDD tests for src/geom/kdtree.hpp — kd-tree over flat double coordinates.
//
// Oracle: brute force (exact kNN selection with the same (dist2, index)
// tie-break; full scan for range queries). Covers uniform random 2D/3D
// clouds, duplicate-heavy clouds, exact integer lattices (the degenerate
// flagship case: massive coordinate ties), all-equal points, and the
// determinism contract (shuffled insertion order -> identical results once
// indices are mapped back through the permutation).
#include "tdd.hpp"

#include "../../src/geom/kdtree.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <vector>

using tdageom::KDTree;

namespace {

// Deterministic xorshift so tests are reproducible without <random> drift.
struct Rng {
  std::uint64_t s = 88172645463325252ull;
  double next() {  // uniform-ish in [-1, 1]
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return static_cast<double>(static_cast<std::int64_t>(s)) /
           static_cast<double>(INT64_MAX);
  }
  std::uint64_t u64() {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return s;
  }
};

using Neighbor = KDTree::Neighbor;

bool neighbor_eq(const Neighbor& a, const Neighbor& b) {
  return a.index == b.index && a.dist2 == b.dist2;
}

bool same_neighbors(const std::vector<Neighbor>& a,
                    const std::vector<Neighbor>& b) {
  if (a.size() != b.size()) return false;
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (!neighbor_eq(a[i], b[i])) return false;
  }
  return true;
}

double dist2_flat(const double* pts, std::size_t i, const double* q, int dim) {
  double s = 0.0;
  for (int c = 0; c < dim; ++c) {
    const double d = pts[i * static_cast<std::size_t>(dim) +
                      static_cast<std::size_t>(c)] -
                     q[c];
    s += d * d;
  }
  return s;
}

// Brute-force kNN: all points by (dist2, index), first min(k, n), ascending.
std::vector<Neighbor> brute_knn(const double* pts, std::size_t n, int dim,
                                const double* q, std::size_t k) {
  std::vector<Neighbor> all;
  all.reserve(n);
  for (std::size_t i = 0; i < n; ++i) {
    all.push_back({i, dist2_flat(pts, i, q, dim)});
  }
  std::sort(all.begin(), all.end(), [](const Neighbor& a, const Neighbor& b) {
    return a.dist2 < b.dist2 || (a.dist2 == b.dist2 && a.index < b.index);
  });
  if (all.size() > k) all.resize(k);
  return all;
}

std::vector<Neighbor> brute_range(const double* pts, std::size_t n, int dim,
                                  const double* q, double r) {
  std::vector<Neighbor> all;
  if (r < 0.0) return all;
  const double r2 = r * r;
  for (std::size_t i = 0; i < n; ++i) {
    const double d2 = dist2_flat(pts, i, q, dim);
    if (d2 <= r2) all.push_back({i, d2});
  }
  std::sort(all.begin(), all.end(), [](const Neighbor& a, const Neighbor& b) {
    return a.dist2 < b.dist2 || (a.dist2 == b.dist2 && a.index < b.index);
  });
  return all;
}

// Fisher-Yates with the local Rng; returns the indices in shuffled order.
std::vector<std::size_t> shuffled_order(std::size_t n, Rng& rng) {
  std::vector<std::size_t> order(n);
  for (std::size_t i = 0; i < n; ++i) order[i] = i;
  for (std::size_t i = n; i > 1; --i) {
    const std::size_t j = rng.u64() % i;
    std::swap(order[i - 1], order[j]);
  }
  return order;
}

}  // namespace

//---------------------------------------------------------------------------
// Degenerate sizes and arguments
//---------------------------------------------------------------------------

TEST(kdtree_empty_tree) {
  const double q3[3] = {0, 0, 0};
  KDTree t(nullptr, 0, 3);
  CHECK(t.empty());
  CHECK(t.knn(q3, 5).empty());
  CHECK(t.range(q3, 1.0).empty());
}

TEST(kdtree_single_point) {
  const double pts[2] = {3.0, 4.0};
  const double q[2] = {0.0, 0.0};
  KDTree t(pts, 1, 2);
  const auto nn = t.knn(q, 1);
  CHECK(nn.size() == 1);
  CHECK(nn[0].index == 0);
  CHECK_CLOSE(nn[0].dist2, 25.0, 1e-15);
  CHECK(t.range(q, 4.999).empty());
  CHECK(t.range(q, 5.0).size() == 1);
}

TEST(kdtree_invalid_dim_throws) {
  const double pts[4] = {0, 0, 0, 0};
  CHECK_THROWS(KDTree(pts, 2, 4));
  CHECK_THROWS(KDTree(pts, 2, 1));
  CHECK_THROWS(KDTree(pts, 2, 0));
}

TEST(kdtree_k_zero_and_negative_radius) {
  const double pts[6] = {0, 0, 1, 0, 0, 1};
  const double q[2] = {0, 0};
  KDTree t(pts, 3, 2);
  CHECK(t.knn(q, 0).empty());
  CHECK(t.range(q, -1.0).empty());
  CHECK(t.range(q, 0.0).size() == 1);  // the point at the origin
}

TEST(kdtree_k_clamps_to_n) {
  const double pts[6] = {0, 0, 1, 0, 0, 1};
  const double q[2] = {0.25, 0.25};
  KDTree t(pts, 3, 2);
  CHECK(same_neighbors(t.knn(q, 100), brute_knn(pts, 3, 2, q, 100)));
  CHECK(t.knn(q, 100).size() == 3);
}

//---------------------------------------------------------------------------
// Input validation (non-finite values break the comparators' strict weak
// ordering, so they are contract violations, not degenerate inputs)
//---------------------------------------------------------------------------

TEST(kdtree_nonfinite_inputs_throw) {
  const double good[6] = {0, 0, 1, 0, 0, 1};
  const double q[2] = {0, 0};
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();

  // build(): NaN and +-inf coordinates rejected at any flat offset.
  for (const double bad : {nan, inf, -inf}) {
    for (const std::size_t off : {0ul, 3ul, 5ul}) {
      std::vector<double> pts(good, good + 6);
      pts[off] = bad;
      CHECK_THROWS(KDTree(pts.data(), 3, 2));
    }
  }

  // Query entry points: non-finite query coordinate or radius rejected.
  KDTree t(good, 3, 2);
  const double q_nan[2] = {0.0, nan};
  const double q_inf[2] = {inf, 0.0};
  CHECK_THROWS(t.knn(q_nan, 1));
  CHECK_THROWS(t.knn(q_inf, 1));
  CHECK_THROWS(t.range(q_nan, 1.0));
  CHECK_THROWS(t.range(q, nan));
  CHECK_THROWS(t.range(q, inf));
  CHECK_THROWS(t.range(q, -inf));
  KDTree::KnnScratch ks;
  KDTree::RangeScratch rs;
  CHECK_THROWS(t.knn_into(q_nan, 1, ks));
  CHECK_THROWS(t.range_into(q, inf, rs));

  // Sanity: the same tree still serves valid queries afterwards.
  CHECK(t.knn(q, 1).size() == 1);
  CHECK(t.range(q, 2.0).size() == 3);
}

//---------------------------------------------------------------------------
// Pinned contract tests (exact outputs, not just brute-force agreement)
//---------------------------------------------------------------------------

// Build tie-break determinism: equal coordinates are ranked by ascending
// index at every split (nth_element on (coord, index)), which fixes both
// the tree shape and every query result for a given (coord, index)
// multiset. These exact sequences hold for ANY correct tree shape; they
// fail if the build tie-break or the heap eviction tie-break changes.
TEST(kdtree_build_tiebreak_determinism_pinned) {
  const double pts[12] = {1, 0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0};
  // indices:             0     1     2     3     4     5
  const double q[2] = {0, 0};
  KDTree t(pts, 6, 2);

  const auto nn = t.knn(q, 6);
  const std::size_t want_idx[6] = {1, 3, 5, 0, 2, 4};
  const double want_d2[6] = {0, 0, 0, 1, 1, 4};
  CHECK(nn.size() == 6);
  for (std::size_t i = 0; i < 6; ++i) {
    CHECK(nn[i].index == want_idx[i]);
    CHECK(nn[i].dist2 == want_d2[i]);
  }

  const auto in_range = t.range(q, 1.0);  // boundary inclusive: dist2 <= 1
  const std::size_t want_r_idx[5] = {1, 3, 5, 0, 2};
  CHECK(in_range.size() == 5);
  for (std::size_t i = 0; i < 5; ++i) {
    CHECK(in_range[i].index == want_r_idx[i]);
  }
}

// Reviewer-constructed adversary for the far-side pruning rule, kept
// verbatim. Three identical points (0,0) at indices 0,1,2: the build
// places root=1 (median by (coord, index) rank), left=0, right=2. Query
// (1,0) with k=1: the root fills the heap at dist2 = 1, and the far-side
// gap diff*diff is ALSO exactly 1, so the far subtree is explored only if
// pruning admits equality (diff*diff <= worst). Left child 0 (dist2 = 1,
// smaller index) then wins the (dist2, index) tie-break. This test FAILS
// if `diff * diff <= worst` is ever "optimized" to `<` — that is why it
// exists; do not delete it when refactoring the traversal.
TEST(kdtree_farside_equality_adversary) {
  const double pts[6] = {0, 0, 0, 0, 0, 0};
  const double q[2] = {1, 0};
  KDTree t(pts, 3, 2);
  const auto nn = t.knn(q, 1);
  CHECK(nn.size() == 1);
  CHECK(nn[0].index == 0);
  CHECK(nn[0].dist2 == 1.0);
}

//---------------------------------------------------------------------------
// Uniform random clouds vs brute force
//---------------------------------------------------------------------------

TEST(kdtree_random_2d_matches_brute_force) {
  Rng rng;
  for (const std::size_t n : {2ul, 3ul, 7ul, 33ul, 257ul, 1024ul}) {
    std::vector<double> pts(n * 2);
    for (auto& v : pts) v = rng.next() * 10.0;
    KDTree t(pts.data(), n, 2);
    KDTree::KnnScratch knn_scratch;
    KDTree::RangeScratch range_scratch;
    for (int qi = 0; qi < 20; ++qi) {
      const double q[2] = {rng.next() * 10.0, rng.next() * 10.0};
      for (const std::size_t k : {1ul, 2ul, 5ul, n / 2 + 1, n, n + 3}) {
        CHECK(same_neighbors(t.knn_into(q, k, knn_scratch),
                             brute_knn(pts.data(), n, 2, q, k)));
      }
      for (const double r : {0.1, 1.0, 5.0, 30.0}) {
        CHECK(same_neighbors(t.range_into(q, r, range_scratch),
                             brute_range(pts.data(), n, 2, q, r)));
      }
    }
  }
}

TEST(kdtree_random_3d_matches_brute_force) {
  Rng rng;
  for (const std::size_t n : {2ul, 5ul, 64ul, 500ul, 2000ul}) {
    std::vector<double> pts(n * 3);
    for (auto& v : pts) v = rng.next() * 10.0;
    KDTree t(pts.data(), n, 3);
    for (int qi = 0; qi < 20; ++qi) {
      const double q[3] = {rng.next() * 10.0, rng.next() * 10.0,
                           rng.next() * 10.0};
      for (const std::size_t k : {1ul, 3ul, 17ul, n, n + 1}) {
        CHECK(same_neighbors(t.knn(q, k),
                             brute_knn(pts.data(), n, 3, q, k)));
      }
      for (const double r : {0.25, 2.0, 12.0, 40.0}) {
        CHECK(same_neighbors(t.range(q, r),
                             brute_range(pts.data(), n, 3, q, r)));
      }
    }
  }
}

// The PCA consumer's pattern: query FROM the data points themselves
// (k includes the query point at dist2 = 0).
TEST(kdtree_self_query_includes_self_first) {
  Rng rng;
  const std::size_t n = 300;
  std::vector<double> pts(n * 3);
  for (auto& v : pts) v = rng.next();
  KDTree t(pts.data(), n, 3);
  for (std::size_t i = 0; i < n; ++i) {
    const double* q = pts.data() + i * 3;
    const auto nn = t.knn(q, 11);
    CHECK(same_neighbors(nn, brute_knn(pts.data(), n, 3, q, 11)));
    CHECK(nn[0].index == i);
    CHECK(nn[0].dist2 == 0.0);
  }
}

//---------------------------------------------------------------------------
// Duplicate-heavy clouds
//---------------------------------------------------------------------------

TEST(kdtree_duplicates_all_distinct_copies_returned) {
  // Five copies of one point, one outlier: kNN at the shared location must
  // return the copies in ascending index order, all at dist2 = 0.
  const double pts[18] = {1, 1, 0, 1, 1, 0, 9, 9, 9, 1, 1, 0, 1, 1, 0, 1, 1, 0};
  const double q[3] = {1, 1, 0};
  KDTree t(pts, 6, 3);
  const auto nn = t.knn(q, 5);
  CHECK(nn.size() == 5);
  for (std::size_t i = 0; i < 5; ++i) {
    CHECK(nn[i].dist2 == 0.0);
    CHECK(nn[i].index == (i < 2 ? i : i + 1));  // indices 0,1,3,4,5 in order
  }
  CHECK(same_neighbors(t.knn(q, 6), brute_knn(pts, 6, 3, q, 6)));
  const auto in_range = t.range(q, 0.0);
  CHECK(in_range.size() == 5);
}

TEST(kdtree_duplicate_heavy_random_vs_brute_force) {
  Rng rng;
  // Points drawn from only 8 distinct locations in 2D and 3D.
  for (const int dim : {2, 3}) {
    std::vector<double> sites(8 * static_cast<std::size_t>(dim));
    for (auto& v : sites) v = rng.next() * 5.0;
    const std::size_t n = 400;
    std::vector<double> pts(n * static_cast<std::size_t>(dim));
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t site = rng.u64() % 8;
      for (int c = 0; c < dim; ++c) {
        pts[i * static_cast<std::size_t>(dim) + static_cast<std::size_t>(c)] =
            sites[site * static_cast<std::size_t>(dim) +
                  static_cast<std::size_t>(c)];
      }
    }
    KDTree t(pts.data(), n, dim);
    for (int qi = 0; qi < 15; ++qi) {
      double q[3] = {};
      for (int c = 0; c < dim; ++c) q[c] = rng.next() * 5.0;
      for (const std::size_t k : {1ul, 10ul, 60ul, n}) {
        CHECK(same_neighbors(t.knn(q, k),
                             brute_knn(pts.data(), n, dim, q, k)));
      }
      CHECK(same_neighbors(t.range(q, 1.5),
                           brute_range(pts.data(), n, dim, q, 1.5)));
      CHECK(same_neighbors(t.range(q, 0.0),
                           brute_range(pts.data(), n, dim, q, 0.0)));
    }
  }
}

TEST(kdtree_all_points_identical) {
  const std::size_t n = 100;
  std::vector<double> pts(n * 2, 7.5);
  const double q[2] = {7.5, 7.5};
  KDTree t(pts.data(), n, 2);
  const auto nn = t.knn(q, 10);
  CHECK(nn.size() == 10);
  for (std::size_t i = 0; i < 10; ++i) {
    CHECK(nn[i].index == i);  // pure index tie-break at dist2 = 0
    CHECK(nn[i].dist2 == 0.0);
  }
  CHECK(t.range(q, 0.0).size() == n);
  CHECK(t.range(q, -1.0).empty());
}

//---------------------------------------------------------------------------
// Exact lattices — the degenerate flagship case (coordinate ties at every
// split level; exact-distance kNN boundary ties).
//---------------------------------------------------------------------------

TEST(kdtree_lattice_2d_vs_brute_force) {
  const int side = 20;
  const std::size_t n = static_cast<std::size_t>(side * side);
  std::vector<double> pts(n * 2);
  for (int i = 0; i < side; ++i) {
    for (int j = 0; j < side; ++j) {
      const std::size_t idx = static_cast<std::size_t>(i * side + j);
      pts[idx * 2] = static_cast<double>(i);
      pts[idx * 2 + 1] = static_cast<double>(j);
    }
  }
  KDTree t(pts.data(), n, 2);
  Rng rng;
  for (int qi = 0; qi < 20; ++qi) {
    // Grid vertices (exact ties) and off-grid queries.
    const double q[2] = {rng.next() * (side - 1),
                         static_cast<double>(qi % side)};
    for (const std::size_t k : {1ul, 4ul, 9ul, 25ul, 61ul}) {
      CHECK(same_neighbors(t.knn(q, k), brute_knn(pts.data(), n, 2, q, k)));
    }
    for (const double r : {1.0, 1.5, 2.0, 3.7}) {
      CHECK(same_neighbors(t.range(q, r), brute_range(pts.data(), n, 2, q, r)));
    }
  }
}

TEST(kdtree_lattice_3d_vs_brute_force) {
  const int side = 8;
  const std::size_t n = static_cast<std::size_t>(side * side * side);
  std::vector<double> pts(n * 3);
  for (int i = 0; i < side; ++i) {
    for (int j = 0; j < side; ++j) {
      for (int l = 0; l < side; ++l) {
        const std::size_t idx =
            static_cast<std::size_t>((i * side + j) * side + l);
        pts[idx * 3] = static_cast<double>(i);
        pts[idx * 3 + 1] = static_cast<double>(j);
        pts[idx * 3 + 2] = static_cast<double>(l);
      }
    }
  }
  KDTree t(pts.data(), n, 3);
  Rng rng;
  for (int qi = 0; qi < 15; ++qi) {
    const double q[3] = {rng.next() * (side - 1), rng.next() * (side - 1),
                         static_cast<double>(qi % side)};
    for (const std::size_t k : {1ul, 7ul, 19ul, 33ul, 100ul}) {
      CHECK(same_neighbors(t.knn(q, k), brute_knn(pts.data(), n, 3, q, k)));
    }
    for (const double r : {1.0, 1.75, 2.0, 2.9}) {
      CHECK(same_neighbors(t.range(q, r), brute_range(pts.data(), n, 3, q, r)));
    }
  }
}

TEST(kdtree_collinear_and_coplanar_clouds) {
  Rng rng;
  // Collinear in 3D: all points on a line.
  const std::size_t n = 150;
  std::vector<double> line(n * 3);
  for (std::size_t i = 0; i < n; ++i) {
    line[i * 3] = static_cast<double>(i) * 0.5;
    line[i * 3 + 1] = 2.0;
    line[i * 3 + 2] = -1.0;
  }
  KDTree tl(line.data(), n, 3);
  for (int qi = 0; qi < 10; ++qi) {
    const double q[3] = {rng.next() * 40.0, 2.0, -1.0};
    CHECK(same_neighbors(tl.knn(q, 9), brute_knn(line.data(), n, 3, q, 9)));
    CHECK(same_neighbors(tl.range(q, 3.0), brute_range(line.data(), n, 3, q, 3.0)));
  }
  // Coplanar in 3D: z = 0 plane, random xy.
  std::vector<double> plane(n * 3);
  for (std::size_t i = 0; i < n; ++i) {
    plane[i * 3] = rng.next() * 10.0;
    plane[i * 3 + 1] = rng.next() * 10.0;
    plane[i * 3 + 2] = 0.0;
  }
  KDTree tp(plane.data(), n, 3);
  for (int qi = 0; qi < 10; ++qi) {
    const double q[3] = {rng.next() * 10.0, rng.next() * 10.0, 0.0};
    CHECK(same_neighbors(tp.knn(q, 9), brute_knn(plane.data(), n, 3, q, 9)));
    CHECK(same_neighbors(tp.range(q, 2.0), brute_range(plane.data(), n, 3, q, 2.0)));
  }
}

//---------------------------------------------------------------------------
// Determinism contract
//---------------------------------------------------------------------------

// Two simulated "platform orderings": the same cloud permuted two ways.
// The contract is determinism for a FIXED index assignment, so outputs are
// compared after mapping the permuted tree's indices back through the
// permutation. For these random clouds no exact cross-point distance ties
// occur, so the mapped-back results are bit-identical; with ties, each
// order would legitimately return its own tie-break winner's identity.
TEST(kdtree_insertion_order_invariance_random) {
  Rng rng;
  const std::size_t n = 500;
  std::vector<double> base(n * 3);
  for (auto& v : base) v = rng.next() * 7.0;
  for (int trial = 0; trial < 5; ++trial) {
    const auto order = shuffled_order(n, rng);
    std::vector<double> shuffled(n * 3);
    for (std::size_t i = 0; i < n; ++i) {
      for (int c = 0; c < 3; ++c) shuffled[i * 3 + c] = base[order[i] * 3 + c];
    }
    KDTree ta(base.data(), n, 3);
    KDTree tb(shuffled.data(), n, 3);
    for (int qi = 0; qi < 10; ++qi) {
      const double q[3] = {rng.next() * 7.0, rng.next() * 7.0,
                           rng.next() * 7.0};
      // Compare bit-for-bit after mapping the shuffled indices back.
      auto from_b_knn = tb.knn(q, 13);
      for (auto& hit : from_b_knn) hit.index = order[hit.index];
      std::sort(from_b_knn.begin(), from_b_knn.end(),
                [](const Neighbor& a, const Neighbor& b) {
                  return a.dist2 < b.dist2 ||
                         (a.dist2 == b.dist2 && a.index < b.index);
                });
      CHECK(same_neighbors(ta.knn(q, 13), from_b_knn));

      auto from_b_range = tb.range(q, 2.5);
      for (auto& hit : from_b_range) hit.index = order[hit.index];
      std::sort(from_b_range.begin(), from_b_range.end(),
                [](const Neighbor& a, const Neighbor& b) {
                  return a.dist2 < b.dist2 ||
                         (a.dist2 == b.dist2 && a.index < b.index);
                });
      CHECK(same_neighbors(ta.range(q, 2.5), from_b_range));
    }
  }
}

// Same comparison on the exact lattice, where every level of the build is
// a coordinate-tie-fest: this is the case where a missing build tie-break
// (rather than a merely different one) would actually diverge. The queries
// avoid exact cross-point distance ties, so mapped-back identities agree.
TEST(kdtree_insertion_order_invariance_lattice) {
  const int side = 12;
  const std::size_t n = static_cast<std::size_t>(side * side);
  std::vector<double> base(n * 2);
  for (int i = 0; i < side; ++i) {
    for (int j = 0; j < side; ++j) {
      base[static_cast<std::size_t>(i * side + j) * 2] = static_cast<double>(i);
      base[static_cast<std::size_t>(i * side + j) * 2 + 1] =
          static_cast<double>(j);
    }
  }
  Rng rng;
  for (int trial = 0; trial < 4; ++trial) {
    const auto order = shuffled_order(n, rng);
    std::vector<double> shuffled(n * 2);
    for (std::size_t i = 0; i < n; ++i) {
      shuffled[i * 2] = base[order[i] * 2];
      shuffled[i * 2 + 1] = base[order[i] * 2 + 1];
    }
    KDTree ta(base.data(), n, 2);
    KDTree tb(shuffled.data(), n, 2);
    for (int qi = 0; qi < 8; ++qi) {
      const double q[2] = {rng.next() * (side - 1), rng.next() * (side - 1)};
      auto from_b = tb.knn(q, 21);
      for (auto& hit : from_b) hit.index = order[hit.index];
      std::sort(from_b.begin(), from_b.end(),
                [](const Neighbor& a, const Neighbor& b) {
                  return a.dist2 < b.dist2 ||
                         (a.dist2 == b.dist2 && a.index < b.index);
                });
      CHECK(same_neighbors(ta.knn(q, 21), from_b));
    }
  }
}

// Repeatability: identical calls on one tree, and identical results from a
// rebuilt tree, agree exactly (guards against hidden scratch state).
TEST(kdtree_repeat_queries_identical) {
  Rng rng;
  const std::size_t n = 200;
  std::vector<double> pts(n * 2);
  for (auto& v : pts) v = rng.next();
  KDTree t1(pts.data(), n, 2);
  KDTree t2(pts.data(), n, 2);
  KDTree::KnnScratch ks;
  KDTree::RangeScratch rs;
  for (int qi = 0; qi < 10; ++qi) {
    const double q[2] = {rng.next(), rng.next()};
    CHECK(same_neighbors(t1.knn(q, 7), t1.knn(q, 7)));
    CHECK(same_neighbors(t1.knn(q, 7), t2.knn(q, 7)));
    CHECK(same_neighbors(t1.knn(q, 7), t1.knn_into(q, 7, ks)));
    CHECK(same_neighbors(t1.range(q, 0.4), t1.range(q, 0.4)));
    CHECK(same_neighbors(t1.range(q, 0.4), t1.range_into(q, 0.4, rs)));
  }
}

// Result ordering contract: ascending (dist2, index), bit-for-bit.
TEST(kdtree_results_sorted_by_dist2_then_index) {
  Rng rng;
  const std::size_t n = 300;
  std::vector<double> pts(n * 3);
  for (auto& v : pts) v = std::floor(rng.next() * 4.0);  // coarse: many ties
  KDTree t(pts.data(), n, 3);
  for (int qi = 0; qi < 10; ++qi) {
    const double q[3] = {rng.next() * 4.0, rng.next() * 4.0, rng.next() * 4.0};
    const auto nn = t.knn(q, 40);
    for (std::size_t i = 1; i < nn.size(); ++i) {
      CHECK(nn[i - 1].dist2 < nn[i].dist2 ||
            (nn[i - 1].dist2 == nn[i].dist2 && nn[i - 1].index < nn[i].index));
    }
    const auto in_range = t.range(q, 2.0);
    for (std::size_t i = 1; i < in_range.size(); ++i) {
      CHECK(in_range[i - 1].dist2 < in_range[i].dist2 ||
            (in_range[i - 1].dist2 == in_range[i].dist2 &&
             in_range[i - 1].index < in_range[i].index));
    }
  }
}

//---------------------------------------------------------------------------
// Bulk-query API (the edge-pruning consumer's pattern)
//---------------------------------------------------------------------------

TEST(kdtree_scratch_reserve_preserves_results) {
  // reserve() pre-sizes the scratch storage; results must be identical
  // whether the scratch was reserved, reused, or fresh.
  Rng rng;
  const std::size_t n = 100;
  std::vector<double> pts(n * 2);
  for (auto& v : pts) v = rng.next() * 5.0;
  KDTree t(pts.data(), n, 2);
  const double q[2] = {1.5, -0.5};
  KDTree::KnnScratch ks;
  ks.reserve(16);
  KDTree::RangeScratch rs;
  rs.reserve(n);
  CHECK(same_neighbors(t.knn_into(q, 9, ks), brute_knn(pts.data(), n, 2, q, 9)));
  CHECK(same_neighbors(t.range_into(q, 2.0, rs),
                       brute_range(pts.data(), n, 2, q, 2.0)));
  CHECK(same_neighbors(t.knn_into(q, 9, ks), t.knn(q, 9)));
  CHECK(same_neighbors(t.range_into(q, 2.0, rs), t.range(q, 2.0)));
}



TEST(kdtree_bulk_range_scratch_reuse) {
  // Candidate-pair enumeration pattern: range query from every point with
  // one shared scratch buffer; every reported pair must satisfy dist <= r
  // and every qualifying pair must be reported (checked against brute force
  // on the aggregate pair SET).
  Rng rng;
  const std::size_t n = 250;
  std::vector<double> pts(n * 3);
  for (auto& v : pts) v = rng.next() * 6.0;
  KDTree t(pts.data(), n, 3);
  const double r = 1.3;
  KDTree::RangeScratch scratch;
  std::vector<std::pair<std::size_t, std::size_t>> tree_pairs;
  for (std::size_t i = 0; i < n; ++i) {
    const auto& hits = t.range_into(pts.data() + i * 3, r, scratch);
    for (const auto& h : hits) {
      CHECK(h.dist2 <= r * r + 1e-12);
      if (h.index > i) tree_pairs.push_back({i, h.index});
    }
  }
  std::vector<std::pair<std::size_t, std::size_t>> brute_pairs;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      if (dist2_flat(pts.data(), i, pts.data() + j * 3, 3) <= r * r) {
        brute_pairs.push_back({i, j});
      }
    }
  }
  std::sort(tree_pairs.begin(), tree_pairs.end());
  CHECK(tree_pairs == brute_pairs);
}
