// MIT License
//
// A NATIVE-TEST ORACLE, NOT PART OF THE MODULE (since 2026-10-15): the module
// computes volume-optimal cycles with this engine's Rust port,
// rust/tda-core/src/voc (the same results, bits and orders, the same error
// texts). This file (until then src/geom/volume_optimal_cycle.hpp) stays here
// as the oracle of test_volume_optimal.cpp, test_volume_optimal_fast.cpp and
// the native differential benchmarks/rust_voc/differential.cpp; nothing in
// src/ includes it.
//
// Clean-room volume-optimal cycles for (n-1)-homology on filtrations that
// triangulate a convex body in R^n (Obayashi, SIAGA 2018 / arXiv:1712.05103,
// §5: Alexander duality + merge-tree).  Implemented from the published
// mathematics only — no HomCloud source was opened, translated, or ported
// (HomCloud is GPL-3.0-or-later).
//
// Scope of this header (MVP):
//   * Merge-tree path for D_{n-1} only (cavities in R^n).
//   * Output: optimal volume as n-simplices and the volume-optimal cycle as
//     the Z_2 boundary of that volume, plus the unique vertex indices of that
//     cycle (the field Explorer wants for highlighting).
// Deferred (see docs/VOLUME_OPTIMAL_CYCLE.md):
//   * General-q L^1 LP volume-optimal cycles (Obayashi §4).
//   * Stable volumes (Obayashi 2023 / arXiv:2109.11711).
//
// Data layout. The complex comes in as flat arrays (simplex i is
// vertices[offsets[i] .. offsets[i + 1]), valued filtrations[i]); every
// simplex is held as its sorted vertex tuple in one array, and faces are found
// through a hash table per dimension keyed by that tuple. The results go out
// as flat arrays too (VolumeOptimalCycleBatch). Only the volume and boundary
// of the pairs that are returned are built: computing one pair does not build
// the others'.
//
// What the results are, exactly (pinned against the previous implementation
// in test/native/test_volume_optimal_fast.cpp):
//   * the filtration is ordered by (value, dimension, sorted vertex list); a
//     vertex set listed twice keeps its first occurrence in that order (on an
//     exact tie, +0 against -0, the one listed first);
//   * results are sorted by (birth, death) with std::stable_sort, so results
//     with equal (birth, death) come in the order the merge tree created
//     them: the filtration walked from its end, so in reverse order of their
//     (n-1)-faces (until 2026-10-15 this was std::sort, whose order of ties
//     depended on the standard library);
//   * volume simplices in depth-first order from the dead cell (last child
//     first), boundary simplices in lexicographic order, cycle vertices
//     ascending.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace tdageom {

/// One (n-1) persistence pair recovered by the merge-tree, with its optimal
/// volume and volume-optimal cycle (Obayashi 2018, Theorem 9).
struct VolumeOptimalCycleResult {
  int dimension = -1;           // always ambient_dim - 1 on success
  double birth = 0.0;
  double death = 0.0;
  std::vector<int> cycle_vertices;                 // unique, sorted
  std::vector<std::vector<int>> cycle_simplices;   // (n-1)-faces with odd boundary multiplicity
  std::vector<std::vector<int>> volume_simplices;  // n-simplices in the optimal volume
  bool found = false;
  std::string method;  // "merge_tree" on success
};

/// A filtered complex as flat arrays: simplex i is
/// vertices[offsets[i] .. offsets[i + 1]) (any vertex order), valued
/// filtrations[i]. `offsets` has count + 1 entries.
struct FlatComplexView {
  const int* vertices = nullptr;
  const std::uint32_t* offsets = nullptr;
  const double* filtrations = nullptr;
  std::size_t count = 0;
};

/// Results as flat arrays, in result order. Result r has
///   volume simplices   volume_offsets[r] .. volume_offsets[r + 1] (in simplices),
///                      ambient_dim + 1 vertices each in volume_vertices;
///   boundary simplices boundary_offsets[r] .. boundary_offsets[r + 1],
///                      ambient_dim vertices each in boundary_vertices;
///   cycle vertices     cycle_vertex_offsets[r] .. cycle_vertex_offsets[r + 1]
///                      in cycle_vertices.
/// The method is always "merge_tree".
struct VolumeOptimalCycleBatch {
  int dimension = -1;  // ambient_dim - 1
  int ambient_dim = 0;
  std::vector<double> birth;
  std::vector<double> death;
  std::vector<std::uint8_t> found;
  std::vector<std::uint32_t> volume_offsets{0};
  std::vector<std::int32_t> volume_vertices;
  std::vector<std::uint32_t> boundary_offsets{0};
  std::vector<std::int32_t> boundary_vertices;
  std::vector<std::uint32_t> cycle_vertex_offsets{0};
  std::vector<std::int32_t> cycle_vertices;

  std::size_t size() const { return birth.size(); }

  /// A result echoing a target pair that was not found.
  void push_not_found(double b, double d) {
    birth.push_back(b);
    death.push_back(d);
    found.push_back(0);
    volume_offsets.push_back(volume_offsets.back());
    boundary_offsets.push_back(boundary_offsets.back());
    cycle_vertex_offsets.push_back(cycle_vertex_offsets.back());
  }

  /// Result r in the per-result form.
  VolumeOptimalCycleResult result(std::size_t r) const {
    VolumeOptimalCycleResult out;
    out.dimension = dimension;
    out.birth = birth[r];
    out.death = death[r];
    out.found = found[r] != 0;
    out.method = "merge_tree";
    const std::size_t vw = std::size_t(ambient_dim) + 1;
    const std::size_t bw = std::size_t(ambient_dim);
    for (std::size_t s = volume_offsets[r]; s < volume_offsets[r + 1]; ++s) {
      out.volume_simplices.emplace_back(volume_vertices.begin() + std::ptrdiff_t(s * vw),
                                        volume_vertices.begin() + std::ptrdiff_t((s + 1) * vw));
    }
    for (std::size_t s = boundary_offsets[r]; s < boundary_offsets[r + 1]; ++s) {
      out.cycle_simplices.emplace_back(boundary_vertices.begin() + std::ptrdiff_t(s * bw),
                                       boundary_vertices.begin() + std::ptrdiff_t((s + 1) * bw));
    }
    out.cycle_vertices.assign(cycle_vertices.begin() + std::ptrdiff_t(cycle_vertex_offsets[r]),
                              cycle_vertices.begin() + std::ptrdiff_t(cycle_vertex_offsets[r + 1]));
    return out;
  }
};

namespace volume_optimal_detail {

/// Union-find with path compression. parent[i] == i means a root.
/// Infinity is a dedicated node at index n_cells (last slot).
class RootForest {
 public:
  explicit RootForest(std::size_t n_finite_cells) : parent_(n_finite_cells + 1) {
    for (std::size_t i = 0; i < parent_.size(); ++i) parent_[i] = int(i);
    infinity_ = int(n_finite_cells);
  }

  int infinity() const { return infinity_; }

  int find(int x) {
    int r = x;
    while (parent_[std::size_t(r)] != r) r = parent_[std::size_t(r)];
    while (parent_[std::size_t(x)] != x) {
      const int next = parent_[std::size_t(x)];
      parent_[std::size_t(x)] = r;
      x = next;
    }
    return r;
  }

  // Attach child_root -> parent_root (caller chooses orientation).
  void link(int child_root, int parent_root) {
    parent_[std::size_t(child_root)] = parent_root;
  }

 private:
  std::vector<int> parent_;
  int infinity_ = 0;
};

/// Simplices of one dimension: sorted vertex tuples of a fixed width, found
/// by an open-addressing hash table on the tuple.
class TupleIndex {
 public:
  explicit TupleIndex(std::size_t width = 0) : width_(width) {}

  void reserve(std::size_t n) {
    std::size_t capacity = 16;
    while (capacity < 2 * n) capacity *= 2;
    slots_.assign(capacity, 0);
    mask_ = capacity - 1;
  }

  /// Record id of the tuple, or -1.
  std::int64_t find(const int* v) const {
    if (slots_.empty()) return -1;
    for (std::size_t s = hash(v) & mask_;; s = (s + 1) & mask_) {
      const std::uint32_t r = slots_[s];
      if (r == 0) return -1;
      if (same_tuple(v, keys_.data() + std::size_t(r - 1) * width_)) return std::int64_t(payload_[r - 1]);
    }
  }

  /// Insert the tuple with `payload` unless it is present; returns whether
  /// it was inserted.
  bool insert_if_absent(const int* v, std::uint32_t payload) {
    if (2 * (payload_.size() + 1) > slots_.size()) grow();
    std::size_t s = hash(v) & mask_;
    for (; slots_[s] != 0; s = (s + 1) & mask_) {
      if (same_tuple(v, keys_.data() + std::size_t(slots_[s] - 1) * width_)) return false;
    }
    keys_.insert(keys_.end(), v, v + width_);
    payload_.push_back(payload);
    slots_[s] = static_cast<std::uint32_t>(payload_.size());
    return true;
  }

 private:
  std::size_t width_;
  std::vector<int> keys_;
  std::vector<std::uint32_t> payload_;
  std::vector<std::uint32_t> slots_;  // record + 1, 0 = empty
  std::size_t mask_ = 0;

  // A plain loop: std::equal on ints becomes a memcmp call, which costs more
  // than the comparison itself for tuples this short.
  bool same_tuple(const int* a, const int* b) const {
    for (std::size_t i = 0; i < width_; ++i) {
      if (a[i] != b[i]) return false;
    }
    return true;
  }

  std::size_t hash(const int* v) const {
    std::uint64_t h = 0x9e3779b97f4a7c15ull ^ std::uint64_t(width_);
    for (std::size_t i = 0; i < width_; ++i) {
      h ^= static_cast<std::uint32_t>(v[i]);
      h *= 0xbf58476d1ce4e5b9ull;
      h ^= h >> 31;
    }
    return static_cast<std::size_t>(h ^ (h >> 29));
  }

  void grow() {
    const std::size_t capacity = std::max<std::size_t>(16, 2 * slots_.size());
    slots_.assign(capacity, 0);
    mask_ = capacity - 1;
    for (std::size_t r = 0; r < payload_.size(); ++r) {
      std::size_t s = hash(keys_.data() + r * width_) & mask_;
      while (slots_[s] != 0) s = (s + 1) & mask_;
      slots_[s] = static_cast<std::uint32_t>(r + 1);
    }
  }
};

/// The merge tree of the dual filtration (Obayashi 2018, Algorithm 3) and
/// what is needed to read optimal volumes off it.
class MergeTree {
 public:
  struct Pair {
    double birth;
    double death;
    std::uint32_t edge;
  };

  MergeTree(const FlatComplexView& in, int ambient_dim) : n_(ambient_dim) {
    if (ambient_dim < 1) {
      throw std::invalid_argument("volume_optimal_cycle: ambient_dim must be >= 1");
    }
    // These are necessary combinatorial preconditions (dimensions, then face
    // closure below). The caller still must provide a triangulation of a
    // convex domain: vertex ids alone cannot certify a geometric embedding or
    // convexity.
    order_filtration(in);
    if (kept_.empty()) return;
    check_closure();
    build_cells_and_incidence();
    if (cells_.empty()) return;
    merge();
  }

  /// The pairs with positive persistence, sorted by (birth, death); ties
  /// keep the tree edges' creation order (a stable sort).
  std::vector<Pair> sorted_pairs() const {
    std::vector<Pair> pairs;
    for (std::uint32_t e = 0; e < edges_.size(); ++e) {
      // A merge whose face and absorbed cell carry the SAME filtration value
      // is a zero-persistence pair: the cavity is born and closed at one
      // instant, so it is not a feature of the diagram and GUDHI does not
      // report it either. The merge itself stays in the tree above — it is a
      // real link, and a longer-lived pair's optimal volume may descend
      // through it — but it emits no volume-optimal cycle. Without this, an
      // alpha complex returns one "cycle" per n-simplex (507 on the 150-point
      // sphere fixture, where the diagram has exactly one finite H2 pair).
      if (!(edges_[e].death > edges_[e].birth)) continue;
      pairs.push_back({edges_[e].birth, edges_[e].death, e});
    }
    std::stable_sort(pairs.begin(), pairs.end(), [](const Pair& a, const Pair& b) {
      if (a.birth != b.birth) return a.birth < b.birth;
      return a.death < b.death;
    });
    return pairs;
  }

  /// Append the optimal volume of tree edge `edge` (the descendants of its
  /// child, child included) and its Z/2 boundary to `out`.
  void append(std::uint32_t edge, VolumeOptimalCycleBatch& out) {
    const Edge& e = edges_[edge];
    const std::size_t vw = std::size_t(n_) + 1;
    const std::size_t bw = std::size_t(n_);

    // Volume: depth-first from the child, last-pushed first. Every node has
    // one parent edge (the tree is a forest), so nothing is reached twice.
    volume_.clear();
    stack_.clear();
    stack_.push_back(e.child);
    while (!stack_.empty()) {
      const std::uint32_t u = stack_.back();
      stack_.pop_back();
      volume_.push_back(u);
      for (std::uint32_t k = child_offsets_[u]; k < child_offsets_[u + 1]; ++k) {
        stack_.push_back(edges_[child_edges_[k]].child);
      }
    }

    // Boundary: (n-1)-faces of odd incidence.
    touched_.clear();
    for (const std::uint32_t u : volume_) {
      const std::uint32_t* f = cell_facets_.data() + std::size_t(u) * vw;
      for (std::size_t i = 0; i < vw; ++i) {
        if (parity_[f[i]] == 0) touched_.push_back(f[i]);
        parity_[f[i]] ^= 1;
      }
    }
    odd_.clear();
    for (const std::uint32_t s : touched_) {
      if (parity_[s] & 1) odd_.push_back(s);
      parity_[s] = 0;
    }
    std::sort(odd_.begin(), odd_.end(), [&](std::uint32_t a, std::uint32_t b) {
      return std::lexicographical_compare(vertices_of(a), vertices_of(a) + bw,
                                          vertices_of(b), vertices_of(b) + bw);
    });

    out.birth.push_back(e.birth);
    out.death.push_back(e.death);
    for (const std::uint32_t u : volume_) {
      const int* v = vertices_of(cells_[u]);
      out.volume_vertices.insert(out.volume_vertices.end(), v, v + vw);
    }
    out.volume_offsets.push_back(out.volume_offsets.back() + std::uint32_t(volume_.size()));
    cycle_.clear();
    for (const std::uint32_t s : odd_) {
      const int* v = vertices_of(s);
      out.boundary_vertices.insert(out.boundary_vertices.end(), v, v + bw);
      cycle_.insert(cycle_.end(), v, v + bw);
    }
    out.boundary_offsets.push_back(out.boundary_offsets.back() + std::uint32_t(odd_.size()));
    std::sort(cycle_.begin(), cycle_.end());
    cycle_.erase(std::unique(cycle_.begin(), cycle_.end()), cycle_.end());
    out.cycle_vertices.insert(out.cycle_vertices.end(), cycle_.begin(), cycle_.end());
    out.cycle_vertex_offsets.push_back(std::uint32_t(out.cycle_vertices.size()));
    out.found.push_back(cycle_.empty() ? 0 : 1);
  }

 private:
  struct Edge {
    std::uint32_t child;   // death n-cell node (finite)
    std::uint32_t parent;  // parent n-cell or infinity
    double birth;
    double death;
  };

  int n_;
  // Input simplices, vertices sorted, by input index.
  std::vector<int> vertices_;
  std::vector<std::uint32_t> offsets_;
  std::vector<double> value_;
  std::vector<int> dimension_;
  // Kept simplices (first occurrence of each vertex set) in filtration order.
  std::vector<std::uint32_t> kept_;
  std::vector<TupleIndex> by_dimension_;  // tuple -> input index of the kept simplex
  // n-cells (node ids) in filtration order, as input indices; their facets.
  std::vector<std::uint32_t> cells_;
  std::vector<std::uint32_t> position_of_cell_;  // order index (1-based) of each cell
  std::vector<std::uint32_t> cell_facets_;      // (n + 1) input indices per cell
  std::vector<std::uint32_t> cofaces_;          // per input index: up to two cells
  std::vector<std::uint8_t> coface_count_;
  std::vector<std::uint32_t> position_;         // per input index: order index (1-based)
  std::vector<Edge> edges_;
  std::vector<std::uint32_t> child_offsets_;    // CSR: tree edges by parent node
  std::vector<std::uint32_t> child_edges_;
  // scratch for append()
  std::vector<std::uint32_t> volume_, stack_, touched_, odd_;
  std::vector<std::uint8_t> parity_;
  std::vector<int> cycle_;

  const int* vertices_of(std::uint32_t s) const { return vertices_.data() + offsets_[s]; }

  void order_filtration(const FlatComplexView& in) {
    const std::size_t count = in.count;
    vertices_.resize(in.offsets[count] - in.offsets[0]);
    offsets_.resize(count + 1);
    value_.resize(count);
    dimension_.resize(count);
    offsets_[0] = 0;
    for (std::size_t i = 0; i < count; ++i) {
      const std::uint32_t a = in.offsets[i], b = in.offsets[i + 1];
      if (a == b) {
        throw std::invalid_argument("volume_optimal_cycle: empty simplex is not allowed");
      }
      if (!std::isfinite(in.filtrations[i])) {
        throw std::invalid_argument("volume_optimal_cycle: filtration values must be finite");
      }
      int* v = vertices_.data() + (a - in.offsets[0]);
      std::copy(in.vertices + a, in.vertices + b, v);
      if (b - a <= 8) {
        for (std::uint32_t k = 1; k < b - a; ++k) {
          const int x = v[k];
          std::uint32_t j = k;
          while (j > 0 && v[j - 1] > x) {
            v[j] = v[j - 1];
            --j;
          }
          v[j] = x;
        }
      } else {
        std::sort(v, v + (b - a));
      }
      for (std::uint32_t k = 1; k < b - a; ++k) {
        if (v[k] == v[k - 1]) {
          throw std::invalid_argument("volume_optimal_cycle: simplex has duplicate vertices");
        }
      }
      offsets_[i + 1] = b - in.offsets[0];
      value_[i] = in.filtrations[i];
      dimension_[i] = static_cast<int>(b - a) - 1;
    }
    // Every simplex was checked above, so this refusal comes after those, as
    // it did when it was checked on the deduplicated list (a duplicate has the
    // dimension of the simplex it duplicates).
    int top = 0;
    for (std::size_t i = 0; i < count; ++i) top = std::max(top, dimension_[i]);
    if (top > n_) {
      throw std::invalid_argument("volume_optimal_cycle: simplex dimension exceeds ambient_dim");
    }
    std::vector<std::uint32_t> order(count);
    for (std::uint32_t i = 0; i < count; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::uint32_t a, std::uint32_t b) {
      if (value_[a] < value_[b]) return true;
      if (value_[a] > value_[b]) return false;
      if (dimension_[a] != dimension_[b]) return dimension_[a] < dimension_[b];
      const int* va = vertices_of(a);
      const int* vb = vertices_of(b);
      const std::size_t m = std::size_t(dimension_[a]) + 1;
      for (std::size_t k = 0; k < m; ++k) {
        if (va[k] != vb[k]) return va[k] < vb[k];
      }
      return a < b;
    });
    // Keep the earliest occurrence, including duplicates at different values
    // that are separated by other simplices in filtration order.
    by_dimension_.clear();
    for (int d = 0; d <= top; ++d) by_dimension_.emplace_back(std::size_t(d) + 1);
    std::vector<std::size_t> per_dimension(std::size_t(top) + 1, 0);
    for (std::size_t i = 0; i < count; ++i) ++per_dimension[std::size_t(dimension_[i])];
    for (int d = 0; d <= top; ++d) by_dimension_[std::size_t(d)].reserve(per_dimension[std::size_t(d)]);
    kept_.clear();
    kept_.reserve(count);
    position_.assign(count, 0);
    for (const std::uint32_t s : order) {
      if (!by_dimension_[std::size_t(dimension_[s])].insert_if_absent(vertices_of(s), s)) continue;
      kept_.push_back(s);
      position_[s] = static_cast<std::uint32_t>(kept_.size());
    }
  }

  std::int64_t find_facet(std::uint32_t s, std::size_t omit, std::vector<int>& facet) const {
    const int* v = vertices_of(s);
    const std::size_t m = std::size_t(dimension_[s]) + 1;
    facet.resize(m - 1);
    std::size_t at = 0;
    for (std::size_t i = 0; i < m; ++i) {
      if (i != omit) facet[at++] = v[i];
    }
    return by_dimension_[std::size_t(dimension_[s]) - 1].find(facet.data());
  }

  // Also collects the n-cells (in filtration order) and the facets of each,
  // which the incidence below reads instead of looking them up again.
  void check_closure() {
    std::vector<int> facet;
    for (const std::uint32_t s : kept_) {
      if (dimension_[s] == 0) continue;
      const std::size_t m = std::size_t(dimension_[s]) + 1;
      const bool cell = dimension_[s] == n_;
      if (cell) cells_.push_back(s);
      for (std::size_t omit = 0; omit < m; ++omit) {
        const std::int64_t f = find_facet(s, omit, facet);
        if (f < 0 || value_[std::size_t(f)] > value_[s]) {
          throw std::invalid_argument(
              "volume_optimal_cycle: input must be face-closed with nondecreasing filtration");
        }
        if (cell) cell_facets_.push_back(static_cast<std::uint32_t>(f));
      }
    }
  }

  void build_cells_and_incidence() {
    const std::size_t vw = std::size_t(n_) + 1;
    if (cells_.empty()) return;
    position_of_cell_.resize(cells_.size());
    cofaces_.assign(2 * value_.size(), 0);
    coface_count_.assign(value_.size(), 0);
    for (std::uint32_t c = 0; c < cells_.size(); ++c) {
      const std::uint32_t s = cells_[c];
      position_of_cell_[c] = position_[s];
      for (std::size_t omit = 0; omit < vw; ++omit) {
        const std::uint32_t f = cell_facets_[std::size_t(c) * vw + omit];
        const std::uint8_t k = coface_count_[f];
        if (k >= 2) {
          throw std::invalid_argument(
              "volume_optimal_cycle: (n-1)-face incident to more than two "
              "n-simplices; complex is not a manifold triangulation of a "
              "domain in R^n");
        }
        cofaces_[2 * std::size_t(f) + k] = c;
        coface_count_[f] = static_cast<std::uint8_t>(k + 1);
      }
    }
  }

  // Algorithm 3: walk the filtration from the end.
  void merge() {
    const std::uint32_t num_cells = static_cast<std::uint32_t>(cells_.size());
    RootForest forest(num_cells);
    const int infinity = forest.infinity();
    // Index comparison key: infinity sorts above every finite cell.
    const std::uint32_t inf_order = static_cast<std::uint32_t>(kept_.size()) + 1;
    const auto order_of_node = [&](int node) -> std::uint32_t {
      return node == infinity ? inf_order : position_of_cell_[std::size_t(node)];
    };
    for (std::size_t k = kept_.size(); k-- > 0;) {
      const std::uint32_t sigma = kept_[k];
      if (dimension_[sigma] != n_ - 1) continue;
      const std::uint8_t incident = coface_count_[sigma];
      // Face not incident to any n-simplex: ignore (not part of the dual).
      if (incident == 0) continue;
      // Pad with infinity when the face is on the boundary (1 coface).
      const int a = int(cofaces_[2 * std::size_t(sigma)]);
      const int b = incident == 2 ? int(cofaces_[2 * std::size_t(sigma) + 1]) : infinity;

      const int ra = forest.find(a);
      const int rb = forest.find(b);
      if (ra == rb) continue;

      int child, parent;
      if (order_of_node(ra) > order_of_node(rb)) {
        // Attach older/smaller (rb) -> younger/larger (ra); death = rb.
        child = rb;
        parent = ra;
      } else {
        child = ra;
        parent = rb;
      }
      forest.link(child, parent);
      // Infinite-death pairs are not volume-optimal-cycle inputs (Obayashi §6).
      if (child == infinity) continue;
      edges_.push_back({std::uint32_t(child), std::uint32_t(parent), value_[sigma],
                        value_[cells_[std::size_t(child)]]});
    }
    // Children in the merge tree, by parent node, in edge order.
    child_offsets_.assign(std::size_t(num_cells) + 2, 0);
    for (const Edge& e : edges_) ++child_offsets_[std::size_t(e.parent) + 1];
    for (std::size_t i = 1; i < child_offsets_.size(); ++i) child_offsets_[i] += child_offsets_[i - 1];
    child_edges_.resize(edges_.size());
    std::vector<std::uint32_t> at(child_offsets_.begin(), child_offsets_.end() - 1);
    for (std::uint32_t e = 0; e < edges_.size(); ++e) child_edges_[at[edges_[e].parent]++] = e;
    parity_.assign(value_.size(), 0);
  }
};

}  // namespace volume_optimal_detail

/// Run Obayashi 2018 Algorithm 3 (merge-tree) and return every finite
/// (n-1) birth-death pair with its optimal volume and volume-optimal cycle.
///
/// @param complex     the filtered complex, flat (any simplex order, any
///                    vertex order inside a simplex)
/// @param ambient_dim n; homology dimension recovered is n-1
///
/// Preconditions (Condition 6 of the paper, checked only lightly):
/// the complex should be a triangulation of a convex set in R^n (e.g. an
/// alpha complex / Delaunay subcomplex). The algorithm still runs on any
/// pure n-dimensional simplicial filtration; results are meaningful when
/// the Alexander-duality hypotheses hold.
inline VolumeOptimalCycleBatch volume_optimal_cycles_merge_tree_flat(
    const FlatComplexView& complex, int ambient_dim) {
  volume_optimal_detail::MergeTree tree(complex, ambient_dim);
  VolumeOptimalCycleBatch out;
  out.dimension = ambient_dim - 1;
  out.ambient_dim = ambient_dim;
  for (const auto& pair : tree.sorted_pairs()) tree.append(pair.edge, out);
  return out;
}

/// The merge-tree volume-optimal cycle whose (birth, death) matches the
/// target pair within `time_tol`: among matches, the longest persistence, the
/// first in result order on ties. Not found: one result echoing the target
/// with found = 0 and nothing else. Only the chosen pair's volume is built.
inline VolumeOptimalCycleBatch volume_optimal_cycle_merge_tree_flat(
    const FlatComplexView& complex, int ambient_dim, double birth, double death,
    double time_tol = 1e-9) {
  if (!std::isfinite(birth) || !std::isfinite(death)) {
    throw std::invalid_argument(
        "volume_optimal_cycle: target birth/death must be finite "
        "(infinite-death pairs have no volume-optimal cycle)");
  }
  if (death < birth) {
    throw std::invalid_argument(
        "volume_optimal_cycle: death must be >= birth");
  }
  volume_optimal_detail::MergeTree tree(complex, ambient_dim);
  VolumeOptimalCycleBatch out;
  out.dimension = ambient_dim - 1;
  out.ambient_dim = ambient_dim;
  const auto pairs = tree.sorted_pairs();
  const volume_optimal_detail::MergeTree::Pair* best = nullptr;
  double best_persist = -1.0;
  for (const auto& r : pairs) {
    if (std::fabs(r.birth - birth) <= time_tol && std::fabs(r.death - death) <= time_tol) {
      const double p = r.death - r.birth;
      if (p > best_persist) {
        best_persist = p;
        best = &r;
      }
    }
  }
  if (best) {
    tree.append(best->edge, out);
  } else {
    out.push_not_found(birth, death);
  }
  return out;
}

namespace volume_optimal_detail {

/// The nested-vector input as flat arrays (validated like the original:
/// ambient dimension first, then the parallel sizes).
struct FlatCopy {
  std::vector<int> vertices;
  std::vector<std::uint32_t> offsets;
  FlatComplexView view;

  FlatCopy(const std::vector<std::vector<int>>& simplex_vertices,
           const std::vector<double>& filtrations, int ambient_dim) {
    if (ambient_dim < 1) {
      throw std::invalid_argument("volume_optimal_cycle: ambient_dim must be >= 1");
    }
    if (simplex_vertices.size() != filtrations.size()) {
      throw std::invalid_argument(
          "volume_optimal_cycle: vertices and filtrations size mismatch");
    }
    offsets.reserve(simplex_vertices.size() + 1);
    offsets.push_back(0);
    for (const auto& s : simplex_vertices) {
      vertices.insert(vertices.end(), s.begin(), s.end());
      offsets.push_back(static_cast<std::uint32_t>(vertices.size()));
    }
    view.vertices = vertices.data();
    view.offsets = offsets.data();
    view.filtrations = filtrations.data();
    view.count = filtrations.size();
  }
};

inline std::vector<VolumeOptimalCycleResult> to_results(const VolumeOptimalCycleBatch& batch) {
  std::vector<VolumeOptimalCycleResult> out;
  out.reserve(batch.size());
  for (std::size_t r = 0; r < batch.size(); ++r) out.push_back(batch.result(r));
  return out;
}

}  // namespace volume_optimal_detail

/// Per-result form of volume_optimal_cycles_merge_tree_flat, for nested
/// vertex lists.
///
/// @param simplex_vertices each simplex as vertex indices (any order)
/// @param filtrations      parallel filtration values (finite)
/// @param ambient_dim      n; homology dimension recovered is n-1
inline std::vector<VolumeOptimalCycleResult>
compute_volume_optimal_cycles_merge_tree(
    const std::vector<std::vector<int>>& simplex_vertices,
    const std::vector<double>& filtrations,
    int ambient_dim) {
  const volume_optimal_detail::FlatCopy flat(simplex_vertices, filtrations, ambient_dim);
  return volume_optimal_detail::to_results(
      volume_optimal_cycles_merge_tree_flat(flat.view, ambient_dim));
}

/// Pick the merge-tree volume-optimal cycle whose (birth, death) matches the
/// target pair within `time_tol`. Prefer exact matches; on ties, the longest
/// persistence among matches.
inline VolumeOptimalCycleResult compute_volume_optimal_cycle_merge_tree(
    const std::vector<std::vector<int>>& simplex_vertices,
    const std::vector<double>& filtrations,
    int ambient_dim,
    double birth,
    double death,
    double time_tol = 1e-9) {
  if (!std::isfinite(birth) || !std::isfinite(death)) {
    throw std::invalid_argument(
        "volume_optimal_cycle: target birth/death must be finite "
        "(infinite-death pairs have no volume-optimal cycle)");
  }
  if (death < birth) {
    throw std::invalid_argument(
        "volume_optimal_cycle: death must be >= birth");
  }
  const volume_optimal_detail::FlatCopy flat(simplex_vertices, filtrations, ambient_dim);
  return volume_optimal_cycle_merge_tree_flat(flat.view, ambient_dim, birth, death, time_tol)
      .result(0);
}

}  // namespace tdageom
