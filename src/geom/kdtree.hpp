// Dependency-free kd-tree over flat double coordinates, dimensions 2 and 3.
//
//   KDTree  — build O(n log n) (nth_element median split, cycling axes);
//             exact k-nearest-neighbors and radius-range queries by squared
//             Euclidean distance; reusable scratch buffers for bulk queries.
//
// Written from scratch for the ellipsoid-complex builders in this module
// (per-point kNN for local PCA; candidate-pair range search for edge
// pruning). Reference algorithm: standard kd-tree construction and search
// (Bentley, "Multidimensional binary search trees used for associative
// searching", CACM 18(9), 1975), squared-distance branch-and-bound as in
// scipy's cKDTree (query_pairs semantics, BSD-licensed — not derived from).
//
// DETERMINISM CONTRACT
// --------------------
// Every comparison that can tie is broken by point index, so query results
// are reproducible bit-for-bit across platforms and insertion orders:
//   * Build: equal split coordinates on the splitting axis are ordered by
//     ascending index (median selected with nth_element on (coord, index)).
//     The median by rank is uniquely defined, so the tree SHAPE does not
//     depend on the order of the input points.
//   * kNN: neighbors are kept in a max-heap keyed by (squared distance,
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
//
// INPUT MODEL
// -----------
// Points are passed as a flat array `coords` of size n * dim (point i at
// coords[i*dim .. i*dim+dim-1]). The tree does not copy or own the
// coordinates; the caller must keep them alive and unmodified while the
// tree is in use. Building twice from the same storage is cheap (the
// permutation buffer is reused).
#pragma once

#include <algorithm>
#include <cstddef>
#include <stdexcept>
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

  // Reusable scratch for kNN queries (the heap storage). For bulk queries
  // (e.g. per-point neighborhoods for local PCA), create one scratch and
  // pass it to every knn_into call: no per-query allocation occurs in the
  // hot path. Not thread-safe by design; one scratch per thread.
  class KnnScratch {
   public:
    KnnScratch() = default;

   private:
    friend class KDTree;
    std::vector<Neighbor> heap;  // worst-first max-heap on (dist2, index)
  };

  // Reusable scratch for range queries (the result buffer; reuse amortizes
  // its growth across bulk calls). One scratch per thread.
  class RangeScratch {
   public:
    RangeScratch() = default;

   private:
    friend class KDTree;
    std::vector<Neighbor> hits;
  };

  KDTree() = default;

  // Build a tree over n points of dimension dim (2 or 3) stored flat.
  // Throws std::invalid_argument if dim is not 2 or 3. The coords pointer
  // must stay valid for the lifetime of the tree.
  KDTree(const double* coords, std::size_t n, int dim) {
    build(coords, n, dim);
  }

  void build(const double* coords, std::size_t n, int dim) {
    if (dim != 2 && dim != 3) {
      throw std::invalid_argument("KDTree: dim must be 2 or 3");
    }
    coords_ = coords;
    n_ = n;
    dim_ = dim;
    perm_.resize(n);
    for (std::size_t i = 0; i < n; ++i) perm_[i] = i;
    nodes_.clear();
    nodes_.reserve(n);
    if (n > 0) build_rec(0, n, 0);
  }

  std::size_t size() const { return n_; }
  int dim() const { return dim_; }
  bool empty() const { return n_ == 0; }

  // The k nearest points to `query` (dim doubles), exact by squared
  // distance. k > n clamps to n; k = 0 or an empty tree returns {}.
  // Result sorted ascending by (dist2, index) — see the determinism
  // contract in the file header.
  std::vector<Neighbor> knn(const double* query, std::size_t k) const {
    KnnScratch scratch;
    return knn_into(query, k, scratch);
  }

  // Allocation-free variant for bulk use: fills and returns the result via
  // the caller's scratch. The returned reference is valid until the next
  // knn_into call on the same scratch.
  const std::vector<Neighbor>& knn_into(const double* query, std::size_t k,
                                        KnnScratch& scratch) const {
    auto& heap = scratch.heap;
    heap.clear();
    if (k > n_) k = n_;
    if (k == 0) return heap;
    heap.reserve(k);
    knn_rec(0, query, k, heap);
    // Sorted ascending by (dist2, index): pop the worst-first heap.
    std::sort_heap(heap.begin(), heap.end(), better);
    return heap;
  }

  // All points within radius r of `query` (i.e. dist2 <= r*r), sorted
  // ascending by (dist2, index). A negative radius returns no points.
  std::vector<Neighbor> range(const double* query, double r) const {
    RangeScratch scratch;
    return range_into(query, r, scratch);
  }

  // Allocation-free variant for bulk use (e.g. candidate-pair pruning:
  // query every point with radius 2*r_max*max_axis). The returned reference
  // is valid until the next range_into call on the same scratch.
  const std::vector<Neighbor>& range_into(const double* query, double r,
                                          RangeScratch& scratch) const {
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
  struct Node {
    std::size_t point;   // index into the input cloud
    std::size_t left;    // node index + 1, 0 = none
    std::size_t right;   // node index + 1, 0 = none
    int axis;            // splitting axis (0 or 1 for 2D, 0..2 for 3D)
  };

  const double* coords_ = nullptr;
  std::size_t n_ = 0;
  int dim_ = 0;
  std::vector<std::size_t> perm_;  // scratch permutation used during build
  std::vector<Node> nodes_;        // node 0 is the root; size == n_

  double coord(std::size_t point, int axis) const {
    return coords_[point * static_cast<std::size_t>(dim_) +
                   static_cast<std::size_t>(axis)];
  }

  double dist2(std::size_t point, const double* query) const {
    const double* p = coords_ + point * static_cast<std::size_t>(dim_);
    double s = 0.0;
    for (int c = 0; c < dim_; ++c) {
      const double d = p[c] - query[c];
      s += d * d;
    }
    return s;
  }

  // Strict ordering "a is a strictly better neighbor than b" by
  // (dist2, index). Used as the heap comparator, so the heap TOP is the
  // worst current neighbor (the greatest element under "better"), and
  // sort_heap with the same comparator yields ascending (dist2, index).
  // The index tie-break keeps both the SET of returned neighbors and their
  // order deterministic.
  static bool better(const Neighbor& a, const Neighbor& b) {
    return a.dist2 < b.dist2 || (a.dist2 == b.dist2 && a.index < b.index);
  }

  // Build the subtree covering perm_[lo, hi) at recursion depth `depth`
  // and return its node index. Median-of-range split on the axis cycling
  // with depth; ties on the split coordinate broken by ascending index, so
  // the rank-median is unique and the shape is insertion-order independent.
  std::size_t build_rec(std::size_t lo, std::size_t hi, int depth) {
    const int axis = depth % dim_;
    const std::size_t mid = lo + (hi - lo) / 2;
    std::nth_element(perm_.begin() + static_cast<std::ptrdiff_t>(lo),
                     perm_.begin() + static_cast<std::ptrdiff_t>(mid),
                     perm_.begin() + static_cast<std::ptrdiff_t>(hi),
                     [&](std::size_t a, std::size_t b) {
                       const double ca = coord(a, axis);
                       const double cb = coord(b, axis);
                       return ca < cb || (ca == cb && a < b);
                     });
    const std::size_t node_idx = nodes_.size();
    nodes_.push_back({perm_[mid], 0, 0, axis});
    if (lo < mid) {
      nodes_[node_idx].left = build_rec(lo, mid, depth + 1) + 1;
    }
    if (mid + 1 < hi) {
      nodes_[node_idx].right = build_rec(mid + 1, hi, depth + 1) + 1;
    }
    return node_idx;
  }

  void knn_rec(std::size_t node_idx, const double* query, std::size_t k,
               std::vector<Neighbor>& heap) const {
    const Node& node = nodes_[node_idx];
    const Neighbor cand{node.point, dist2(node.point, query)};
    if (heap.size() < k) {
      heap.push_back(cand);
      std::push_heap(heap.begin(), heap.end(), better);
    } else if (better(cand, heap.front())) {
      // Strictly better than the current worst: exact ties (dist2 AND
      // index) are impossible since indices are unique.
      std::pop_heap(heap.begin(), heap.end(), better);
      heap.back() = cand;
      std::push_heap(heap.begin(), heap.end(), better);
    }

    const double diff = query[node.axis] - coord(node.point, node.axis);
    // Visit the near side first so the heap fills with good candidates
    // before the far side is considered.
    const std::size_t near_sub = diff <= 0.0 ? node.left : node.right;
    const std::size_t far_sub = diff <= 0.0 ? node.right : node.left;
    if (near_sub != 0) knn_rec(near_sub - 1, query, k, heap);
    if (far_sub != 0) {
      const double worst =
          heap.size() < k ? -1.0 /* sentinel: not full yet */ : heap.front().dist2;
      // diff*diff is the squared distance to the splitting plane; any point
      // on the far side is at least this far. Explore on equality: a far
      // point at exactly the current worst distance may still win the
      // (dist2, index) tie-break against the heap top.
      if (heap.size() < k || diff * diff <= worst) {
        knn_rec(far_sub - 1, query, k, heap);
      }
    }
  }

  void range_rec(std::size_t node_idx, const double* query, double r2,
                 std::vector<Neighbor>& hits) const {
    const Node& node = nodes_[node_idx];
    const double d2 = dist2(node.point, query);
    if (d2 <= r2) hits.push_back({node.point, d2});

    const double diff = query[node.axis] - coord(node.point, node.axis);
    const std::size_t near_sub = diff <= 0.0 ? node.left : node.right;
    const std::size_t far_sub = diff <= 0.0 ? node.right : node.left;
    if (near_sub != 0) range_rec(near_sub - 1, query, r2, hits);
    if (far_sub != 0 && diff * diff <= r2) {
      range_rec(far_sub - 1, query, r2, hits);
    }
  }
};

}  // namespace tdageom
