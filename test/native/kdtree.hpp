// ORACLE (test/native only). Until 2026-10-15 this file was src/geom/kdtree.hpp
// and part of the module; the module now runs its Rust port,
// rust/tda-core/src/geometry/kdtree.rs, which gives the same bits
// (test_rust_geometry.cpp compares them). Kept unchanged below as the
// reference of the native tests.
//
// Dependency-free kd-tree over flat double coordinates, dimensions 2 and 3.
//
//   KDTree  — build O(n log n) (nth_element median split, cycling axes,
//             leaves of up to 16 points); exact k-nearest-neighbors and
//             radius-range queries by squared Euclidean distance; reusable
//             scratch buffers for bulk queries.
//
// Written from scratch for the ellipsoid-complex builders in this module
// (per-point kNN for local PCA; candidate-pair range search for edge
// pruning); its first user is the witness complex (nearest landmarks per
// witness, src/geom/witness_complex.hpp). Reference algorithm: standard
// kd-tree construction and search (Bentley, "Multidimensional binary search
// trees used for associative searching", CACM 18(9), 1975), with bucket
// leaves as in Friedman, Bentley and Finkel, "An algorithm for finding best
// matches in logarithmic expected time", ACM TOMS 3(3), 1977;
// squared-distance branch-and-bound as in scipy's cKDTree (query_pairs
// semantics, BSD-licensed — not derived from).
//
// DETERMINISM CONTRACT
// --------------------
// Every comparison that can tie is broken by point index, so results are
// reproducible bit-for-bit across platforms and repeated runs FOR A FIXED
// index assignment (the same (coordinate, index) pairs). This is exactly
// the guarantee the fixture methodology needs: fixtures are generated and
// consumed with one fixed index assignment. Note what is NOT promised:
// results are not stable point identities under reordering. Permuting a
// cloud with coordinate ties yields a DIFFERENT index assignment, and its
// results are those of the permuted indices' tie-break winners — e.g.
// points (-1,0) at index 0 and (1,0) at index 1, swapped, then queried at
// (0,0) with k=1: both orders return "index 0", a different point each
// time. Consumers that need identities stable under reordering must carry
// their own tie-break keys.
//   * Build: equal split coordinates on the splitting axis are ordered by
//     ascending index (median selected with nth_element on (coord, index)).
//     The median by rank is uniquely defined, so the tree SHAPE is fully
//     determined by the (coordinate, index) multiset — it does not depend
//     on nth_element's internal visiting order, but it does depend on the
//     index assignment (permuting tied points permutes the shape).
//   * kNN: neighbors are kept in a buffer sorted by (squared distance,
//     index); equal distances admit the smaller index first. The result is
//     returned sorted ascending by (dist2, index).
//   * Range: hits are collected depth-first and returned sorted ascending by
//     (dist2, index), so the emission order does not depend on the tree's
//     internal layout either.
// Coordinates are compared and accumulated as doubles with no epsilon
// slack: this is an exact-distance index; degeneracy handling (duplicate
// points, collinear/coplanar clouds) is by unique index tie-breaks, not by
// tolerance. Degenerate inputs are all valid: n = 0 and n = 1 trees work,
// k > n clamps to n, radius < 0 returns no points.
// Cross-platform bit-identity additionally assumes identical floating-point
// semantics everywhere (IEEE-754 doubles, no FMA-contraction differences
// between compilation units); fixtures are generated and consumed
// per-toolchain.
//
// INPUT DOMAIN
// ------------
// All coordinates, query points, and radii must be finite. build() and the
// query entry points validate this and throw std::invalid_argument
// otherwise — non-finite values would violate the strict weak ordering
// required by nth_element and the neighbor comparators (NaN compares false
// both ways), which is undefined behavior, not merely a wrong answer.
// Furthermore coordinates and radii must satisfy |value| < ~1e150 so that
// squared distances stay finite in double arithmetic (1e150^2 = 1e300,
// near DBL_MAX ~ 1.8e308). Larger magnitudes overflow dist2 to +inf and
// are NOT rejected; staying inside the domain is the caller's contract
// (geometry-kernel standard practice).
//
// KNOWN BEHAVIOR
// --------------
// An all-duplicate (or heavily duplicated) cloud degrades kNN to O(n) per
// query: every splitting-plane gap is 0 and the far-side rule
// (0 <= worst) explores both children everywhere, so no pruning happens.
// Range queries on such clouds scan fully for the same reason. Results
// stay exact; only the acceleration is lost. This is accepted behavior —
// the index tie-break keeps answers deterministic regardless — and no
// deduplication optimization is implemented.
//
// INPUT MODEL
// -----------
// Points are passed as a flat array `coords` of size n * dim (point i at
// coords[i*dim .. i*dim+dim-1]). The build copies them into leaf order
// (each leaf's points contiguous), so the caller's array is read only
// during build(). Building again reuses the tree's buffers.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace tdageom {

class KDTree {
 public:
  // A query hit: index into the input cloud and squared Euclidean distance.
  struct Neighbor {
    std::size_t index;
    double dist2;
  };

  // Reusable scratch for kNN queries (the neighbor buffer). For bulk queries
  // (e.g. per-point neighborhoods for local PCA), create one scratch and
  // pass it to every knn_into call: no per-query allocation occurs in the
  // hot path once the scratch has grown to k. Not thread-safe by design;
  // one scratch per thread.
  class KnnScratch {
   public:
    KnnScratch() = default;

    // Pre-size the buffer for queries asking for up to k neighbors.
    // Optional: knn_into grows the storage to k on its own; reserve() just
    // moves that one-time allocation out of the first query.
    void reserve(std::size_t k) { best.reserve(k); }

   private:
    friend class KDTree;
    std::vector<Neighbor> best;  // ascending (dist2, index), at most k
  };

  // Reusable scratch for range queries (the result buffer; reuse amortizes
  // its growth across bulk calls). One scratch per thread.
  class RangeScratch {
   public:
    RangeScratch() = default;

    // Pre-size the result buffer for range queries returning up to n hits.
    // Optional: range_into grows the buffer on its own.
    void reserve(std::size_t n) { hits.reserve(n); }

   private:
    friend class KDTree;
    std::vector<Neighbor> hits;
  };

  KDTree() = default;

  // Build a tree over n points of dimension dim (2 or 3) stored flat.
  // Throws std::invalid_argument if dim is not 2 or 3, or if any
  // coordinate is non-finite (see INPUT DOMAIN in the file header).
  KDTree(const double* coords, std::size_t n, int dim) {
    build(coords, n, dim);
  }

  void build(const double* coords, std::size_t n, int dim) {
    if (dim != 2 && dim != 3) {
      throw std::invalid_argument("KDTree: dim must be 2 or 3");
    }
    for (std::size_t i = 0; i < n * static_cast<std::size_t>(dim); ++i) {
      if (!std::isfinite(coords[i])) {
        throw std::invalid_argument(
            "KDTree: coordinates must be finite (NaN or infinity at flat "
            "offset " +
            std::to_string(i) + ")");
      }
    }
    n_ = n;
    dim_ = dim;
    perm_.resize(n);
    for (std::size_t i = 0; i < n; ++i) perm_[i] = i;
    nodes_.clear();
    nodes_.reserve(2 * (n / kLeafSize) + 2);
    if (n > 0) build_rec(coords, 0, n, 0);
    // Points in leaf order: leaf [first, second) is points_[first .. second).
    points_.resize(n * static_cast<std::size_t>(dim));
    for (std::size_t i = 0; i < n; ++i) {
      std::copy(coords + perm_[i] * static_cast<std::size_t>(dim),
                coords + (perm_[i] + 1) * static_cast<std::size_t>(dim),
                points_.begin() + std::ptrdiff_t(i * static_cast<std::size_t>(dim)));
    }
  }

  std::size_t size() const { return n_; }
  int dim() const { return dim_; }
  bool empty() const { return n_ == 0; }

  // The k nearest points to `query` (dim doubles), exact by squared
  // distance. k > n clamps to n; k = 0 or an empty tree returns {}.
  // Result sorted ascending by (dist2, index) — see the determinism
  // contract in the file header. Throws std::invalid_argument if any
  // query coordinate is non-finite.
  std::vector<Neighbor> knn(const double* query, std::size_t k) const {
    KnnScratch scratch;
    return knn_into(query, k, scratch);
  }

  // Bulk variant: fills and returns the result via the caller's scratch.
  // Allocation-free once the scratch has grown to k (it grows on first use;
  // KnnScratch::reserve(k) pre-sizes it). The returned reference is valid
  // until the next knn_into call on the same scratch.
  const std::vector<Neighbor>& knn_into(const double* query, std::size_t k,
                                        KnnScratch& scratch) const {
    check_query(query);
    auto& best = scratch.best;
    best.clear();
    if (k > n_) k = n_;
    if (k == 0) return best;
    best.reserve(k);
    if (dim_ == 3) {
      knn_rec<3>(0, query, k, best);
    } else {
      knn_rec<2>(0, query, k, best);
    }
    return best;
  }

  // All points within radius r of `query` (i.e. dist2 <= r*r), sorted
  // ascending by (dist2, index). A negative radius returns no points.
  // Throws std::invalid_argument if any query coordinate or the radius is
  // non-finite.
  std::vector<Neighbor> range(const double* query, double r) const {
    RangeScratch scratch;
    return range_into(query, r, scratch);
  }

  // Bulk variant (e.g. candidate-pair pruning: query every point with
  // radius 2*r_max*max_axis). Allocation-free once the scratch has grown to
  // the largest result (RangeScratch::reserve(n) pre-sizes it). The
  // returned reference is valid until the next range_into call on the same
  // scratch.
  const std::vector<Neighbor>& range_into(const double* query, double r,
                                          RangeScratch& scratch) const {
    check_query(query);
    if (!std::isfinite(r)) {
      throw std::invalid_argument("KDTree: radius must be finite");
    }
    auto& hits = scratch.hits;
    hits.clear();
    if (n_ > 0 && r >= 0.0) range_rec(0, query, r * r, hits);
    std::sort(hits.begin(), hits.end(),
              [](const Neighbor& a, const Neighbor& b) {
                return a.dist2 < b.dist2 ||
                       (a.dist2 == b.dist2 && a.index < b.index);
              });
    return hits;
  }

 private:
  // At most this many points per leaf. Scanning a few points in a row costs
  // less than descending to each one: measured in wasm on the witness
  // complex's landmark queries (10,000 queries, k = 8 and 16, 30 to 3,000
  // points), 16 per leaf beat 4, 6, 8, 12, 24 and 32, and was 1.7x faster
  // than one point per node at 300 points.
  static constexpr std::size_t kLeafSize = 16;

  struct Node {
    double split;        // internal: coordinate of the median on `axis`
    std::size_t first;   // leaf: first point (leaf order); internal: left child
    std::size_t second;  // leaf: one past its last point; internal: right child
    int axis;            // internal: splitting axis; -1 for a leaf
  };

  std::size_t n_ = 0;
  int dim_ = 0;
  std::vector<std::size_t> perm_;  // leaf order -> input index
  std::vector<double> points_;     // coordinates in leaf order
  std::vector<Node> nodes_;        // node 0 is the root

  // Query-entry validation (see INPUT DOMAIN in the file header): a
  // non-finite coordinate would break the strict weak ordering of the
  // build/neighbor comparators, so it is rejected here, before any recursion.
  void check_query(const double* query) const {
    for (int c = 0; c < dim_; ++c) {
      if (!std::isfinite(query[c])) {
        throw std::invalid_argument(
            "KDTree: query coordinates must be finite (NaN or infinity at "
            "component " +
            std::to_string(c) + ")");
      }
    }
  }

  // Squared distance of the point in leaf slot i, as point minus query per
  // coordinate, squared and summed in coordinate order.
  template <int D>
  double dist2(std::size_t i, const double* query) const {
    const double* p = points_.data() + i * D;
    double s = 0.0;
    for (int c = 0; c < D; ++c) {
      const double d = p[c] - query[c];
      s += d * d;
    }
    return s;
  }

  // Strict ordering "a is a strictly better neighbor than b" by
  // (dist2, index). The index tie-break keeps both the SET of returned
  // neighbors and their order deterministic.
  static bool better(const Neighbor& a, const Neighbor& b) {
    return a.dist2 < b.dist2 || (a.dist2 == b.dist2 && a.index < b.index);
  }

  // Build the subtree covering perm_[lo, hi) at recursion depth `depth`
  // and return its node index. Median-of-range split on the axis cycling
  // with depth, ties on the split coordinate broken by ascending index, so
  // the rank-median is unique and the shape is fixed by the (coordinate,
  // index) multiset alone — not by nth_element's visiting order, but (per
  // the header contract) NOT invariant under permuting tied points. The
  // median and everything after it go right: every point on the left has
  // a coordinate <= split on the axis, every point on the right >= split.
  std::size_t build_rec(const double* coords, std::size_t lo, std::size_t hi, int depth) {
    const std::size_t node_idx = nodes_.size();
    nodes_.push_back({0.0, lo, hi, -1});
    if (hi - lo <= kLeafSize) return node_idx;
    const int axis = depth % dim_;
    const std::size_t mid = lo + (hi - lo) / 2;
    const auto coord = [&](std::size_t point) {
      return coords[point * static_cast<std::size_t>(dim_) + static_cast<std::size_t>(axis)];
    };
    std::nth_element(perm_.begin() + static_cast<std::ptrdiff_t>(lo),
                     perm_.begin() + static_cast<std::ptrdiff_t>(mid),
                     perm_.begin() + static_cast<std::ptrdiff_t>(hi),
                     [&](std::size_t a, std::size_t b) {
                       const double ca = coord(a);
                       const double cb = coord(b);
                       return ca < cb || (ca == cb && a < b);
                     });
    const double split = coord(perm_[mid]);
    const std::size_t left = build_rec(coords, lo, mid, depth + 1);
    const std::size_t right = build_rec(coords, mid, hi, depth + 1);
    nodes_[node_idx] = {split, left, right, axis};
    return node_idx;
  }

  template <int D>
  void knn_rec(std::size_t node_idx, const double* query, std::size_t k,
               std::vector<Neighbor>& best) const {
    const Node& node = nodes_[node_idx];
    if (node.axis < 0) {
      for (std::size_t i = node.first; i < node.second; ++i) {
        const Neighbor cand{perm_[i], dist2<D>(i, query)};
        std::size_t at;
        if (best.size() < k) {
          at = best.size();
          best.push_back(cand);
        } else if (better(cand, best.back())) {
          // Strictly better than the current worst: exact ties (dist2 AND
          // index) are impossible since indices are unique.
          at = k - 1;
        } else {
          continue;
        }
        while (at > 0 && better(cand, best[at - 1])) {
          best[at] = best[at - 1];
          --at;
        }
        best[at] = cand;
      }
      return;
    }
    const double diff = query[node.axis] - node.split;
    // Visit the near side first so the buffer fills with good candidates
    // before the far side is considered.
    const std::size_t near_sub = diff < 0.0 ? node.first : node.second;
    const std::size_t far_sub = diff < 0.0 ? node.second : node.first;
    knn_rec<D>(near_sub, query, k, best);
    // diff*diff is the squared distance to the splitting plane; any point
    // on the far side is at least this far. Explore on equality: a far
    // point at exactly the current worst distance may still win the
    // (dist2, index) tie-break against the worst kept one.
    if (best.size() < k || diff * diff <= best.back().dist2) {
      knn_rec<D>(far_sub, query, k, best);
    }
  }

  void range_rec(std::size_t node_idx, const double* query, double r2,
                 std::vector<Neighbor>& hits) const {
    const Node& node = nodes_[node_idx];
    if (node.axis < 0) {
      for (std::size_t i = node.first; i < node.second; ++i) {
        const double d2 = dim_ == 3 ? dist2<3>(i, query) : dist2<2>(i, query);
        if (d2 <= r2) hits.push_back({perm_[i], d2});
      }
      return;
    }
    const double diff = query[node.axis] - node.split;
    const std::size_t near_sub = diff < 0.0 ? node.first : node.second;
    const std::size_t far_sub = diff < 0.0 ? node.second : node.first;
    range_rec(near_sub, query, r2, hits);
    if (diff * diff <= r2) range_rec(far_sub, query, r2, hits);
  }
};

}  // namespace tdageom
