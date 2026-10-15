// FROZEN REFERENCE. Do not edit, do not "fix".
//
// This is src/geom/volume_optimal_cycle.hpp as it stood at 07d79435
// (feat/engine-routing, 2026-10-05), the merge-tree implementation that the
// flat / hash-map rewrite replaced. test_volume_optimal_fast.cpp compares the
// shipped implementation against it: every result, every value bit, the
// order of results, of volume simplices and of boundary simplices. The
// changes: the namespace (tdageom -> volume_optimal_reference), so both can
// be included in one test, and, on 2026-10-15, the final sort of the results
// (std::sort -> std::stable_sort), re-pinned with the shipped header's so
// that results with equal (birth, death) keep the merge tree's creation
// order instead of an order that depends on the standard library.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace volume_optimal_reference {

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

namespace volume_optimal_detail {

struct OrderedSimplex {
  std::vector<int> vertices;  // sorted ascending
  double filtration = 0.0;
  int dimension = 0;          // vertices.size() - 1
  int order_index = 0;        // 1..K after Condition-1 ordering
};

inline std::vector<int> sorted_vertices(std::vector<int> v) {
  std::sort(v.begin(), v.end());
  return v;
}

inline bool filtration_less(const OrderedSimplex& a, const OrderedSimplex& b) {
  if (a.filtration < b.filtration) return true;
  if (a.filtration > b.filtration) return false;
  if (a.dimension < b.dimension) return true;
  if (a.dimension > b.dimension) return false;
  return a.vertices < b.vertices;
}

inline std::vector<OrderedSimplex> order_filtration(
    const std::vector<std::vector<int>>& simplex_vertices,
    const std::vector<double>& filtrations) {
  if (simplex_vertices.size() != filtrations.size()) {
    throw std::invalid_argument(
        "volume_optimal_cycle: vertices and filtrations size mismatch");
  }
  std::vector<OrderedSimplex> ordered;
  ordered.reserve(simplex_vertices.size());
  for (std::size_t i = 0; i < simplex_vertices.size(); ++i) {
    if (simplex_vertices[i].empty()) {
      throw std::invalid_argument(
          "volume_optimal_cycle: empty simplex is not allowed");
    }
    if (!std::isfinite(filtrations[i])) {
      throw std::invalid_argument(
          "volume_optimal_cycle: filtration values must be finite");
    }
    OrderedSimplex s;
    s.vertices = sorted_vertices(simplex_vertices[i]);
    for (std::size_t k = 1; k < s.vertices.size(); ++k) {
      if (s.vertices[k] == s.vertices[k - 1]) {
        throw std::invalid_argument(
            "volume_optimal_cycle: simplex has duplicate vertices");
      }
    }
    s.filtration = filtrations[i];
    s.dimension = static_cast<int>(s.vertices.size()) - 1;
    ordered.push_back(std::move(s));
  }
  std::sort(ordered.begin(), ordered.end(), filtration_less);
  // Keep the earliest occurrence, including duplicates at different values
  // that are separated by other simplices in filtration order.
  {
    std::map<std::vector<int>, OrderedSimplex> uniq;
    for (auto& s : ordered) {
      if (uniq.find(s.vertices) == uniq.end()) uniq.emplace(s.vertices, s);
    }
    ordered.clear();
    for (auto& entry : uniq) ordered.push_back(std::move(entry.second));
    std::sort(ordered.begin(), ordered.end(), filtration_less);
  }
  for (std::size_t i = 0; i < ordered.size(); ++i) {
    ordered[i].order_index = static_cast<int>(i) + 1;
  }
  return ordered;
}

// Union-find with path compression. parent[i] == i means a root.
// Infinity is a dedicated node at index n_cells (last slot).
class RootForest {
 public:
  explicit RootForest(std::size_t n_finite_cells)
      : parent_(n_finite_cells + 1), rank_(n_finite_cells + 1, 0) {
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
  std::vector<int> rank_;
  int infinity_ = 0;
};

struct TreeEdge {
  int child = -1;   // death n-cell node (finite)
  int parent = -1;  // parent n-cell or infinity
  int birth_order = 0;
  double birth = 0.0;
  double death = 0.0;
};

inline std::vector<std::vector<int>> facets_of(
    const std::vector<int>& n_simplex_vertices) {
  std::vector<std::vector<int>> facets;
  const std::size_t m = n_simplex_vertices.size();
  facets.reserve(m);
  for (std::size_t omit = 0; omit < m; ++omit) {
    std::vector<int> face;
    face.reserve(m - 1);
    for (std::size_t i = 0; i < m; ++i) {
      if (i == omit) continue;
      face.push_back(n_simplex_vertices[i]);
    }
    facets.push_back(std::move(face));
  }
  return facets;
}

inline std::vector<int> unique_sorted_vertices(
    const std::vector<std::vector<int>>& faces) {
  std::vector<int> verts;
  for (const auto& f : faces) {
    verts.insert(verts.end(), f.begin(), f.end());
  }
  std::sort(verts.begin(), verts.end());
  verts.erase(std::unique(verts.begin(), verts.end()), verts.end());
  return verts;
}

}  // namespace volume_optimal_detail

/// Run Obayashi 2018 Algorithm 3 (merge-tree) and return every finite
/// (n-1) birth-death pair with its optimal volume and volume-optimal cycle.
///
/// @param simplex_vertices each simplex as vertex indices (any order)
/// @param filtrations      parallel filtration values (finite)
/// @param ambient_dim      n; homology dimension recovered is n-1
///
/// Preconditions (Condition 6 of the paper, checked only lightly):
/// the complex should be a triangulation of a convex set in R^n (e.g. an
/// alpha complex / Delaunay subcomplex). The algorithm still runs on any
/// pure n-dimensional simplicial filtration; results are meaningful when
/// the Alexander-duality hypotheses hold.
inline std::vector<VolumeOptimalCycleResult>
compute_volume_optimal_cycles_merge_tree(
    const std::vector<std::vector<int>>& simplex_vertices,
    const std::vector<double>& filtrations,
    int ambient_dim) {
  using namespace volume_optimal_detail;

  if (ambient_dim < 1) {
    throw std::invalid_argument(
        "volume_optimal_cycle: ambient_dim must be >= 1");
  }

  const auto ordered = order_filtration(simplex_vertices, filtrations);
  if (ordered.empty()) {
    return {};
  }

  // These are necessary combinatorial preconditions. The caller still must
  // provide a triangulation of a convex domain: vertex ids alone cannot
  // certify a geometric embedding or convexity.
  std::map<std::vector<int>, double> face_filtration;
  for (const auto& s : ordered) {
    if (s.dimension > ambient_dim) throw std::invalid_argument("volume_optimal_cycle: simplex dimension exceeds ambient_dim");
    face_filtration[s.vertices] = s.filtration;
  }
  for (const auto& s : ordered) if (s.dimension > 0) {
    for (const auto& face : facets_of(s.vertices)) {
      const auto it = face_filtration.find(face);
      if (it == face_filtration.end() || it->second > s.filtration) {
        throw std::invalid_argument("volume_optimal_cycle: input must be face-closed with nondecreasing filtration");
      }
    }
  }

  // Collect n-simplices in filtration order.
  struct NCell {
    std::vector<int> vertices;
    double filtration = 0.0;
    int order_index = 0;
  };
  std::vector<NCell> n_cells;
  std::map<std::vector<int>, int> n_cell_index;  // sorted verts -> node id

  for (const auto& s : ordered) {
    if (s.dimension != ambient_dim) continue;
    NCell cell;
    cell.vertices = s.vertices;
    cell.filtration = s.filtration;
    cell.order_index = s.order_index;
    const int id = static_cast<int>(n_cells.size());
    n_cell_index[s.vertices] = id;
    n_cells.push_back(std::move(cell));
  }

  if (n_cells.empty()) {
    return {};
  }

  // Face key -> up to two incident n-cell ids.
  std::map<std::vector<int>, std::vector<int>> face_to_cells;
  for (std::size_t i = 0; i < n_cells.size(); ++i) {
    for (auto& face : facets_of(n_cells[i].vertices)) {
      face_to_cells[face].push_back(static_cast<int>(i));
    }
  }

  // Index comparison key: infinity sorts above every finite cell.
  const int inf_order = ordered.back().order_index + 1;
  auto order_of_node = [&](int node) -> int {
    if (node == static_cast<int>(n_cells.size())) return inf_order;  // infinity
    return n_cells[std::size_t(node)].order_index;
  };

  RootForest forest(n_cells.size());
  const int infinity = forest.infinity();
  std::vector<TreeEdge> edges;
  // children[node] = list of edge indices whose parent == node
  std::vector<std::vector<int>> children(n_cells.size() + 1);

  // Algorithm 3: walk the filtration from the end.
  for (int k = static_cast<int>(ordered.size()); k >= 1; --k) {
    const auto& sigma = ordered[std::size_t(k - 1)];
    if (sigma.dimension == ambient_dim) {
      // Node already registered in n_cells; nothing else to do.
      continue;
    }
    if (sigma.dimension != ambient_dim - 1) continue;

    auto it = face_to_cells.find(sigma.vertices);
    std::vector<int> incident;
    if (it != face_to_cells.end()) incident = it->second;
    // Pad with infinity when the face is on the boundary (0 or 1 coface).
    if (incident.size() > 2) {
      throw std::invalid_argument(
          "volume_optimal_cycle: (n-1)-face incident to more than two "
          "n-simplices; complex is not a manifold triangulation of a "
          "domain in R^n");
    }
    int a = infinity;
    int b = infinity;
    if (incident.size() == 1) {
      a = incident[0];
      b = infinity;
    } else if (incident.size() == 2) {
      a = incident[0];
      b = incident[1];
    } else {
      // Face not incident to any n-simplex: ignore (not part of the dual).
      continue;
    }

    const int ra = forest.find(a);
    const int rb = forest.find(b);
    if (ra == rb) continue;

    const int oa = order_of_node(ra);
    const int ob = order_of_node(rb);
    TreeEdge e;
    e.birth_order = sigma.order_index;
    e.birth = sigma.filtration;
    if (oa > ob) {
      // Attach older/smaller (rb) -> younger/larger (ra); death = rb.
      e.child = rb;
      e.parent = ra;
      e.death = (rb == infinity)
                    ? std::numeric_limits<double>::infinity()
                    : n_cells[std::size_t(rb)].filtration;
      forest.link(rb, ra);
    } else {
      e.child = ra;
      e.parent = rb;
      e.death = (ra == infinity)
                    ? std::numeric_limits<double>::infinity()
                    : n_cells[std::size_t(ra)].filtration;
      forest.link(ra, rb);
    }
    // Infinite-death pairs are not volume-optimal-cycle inputs (Obayashi §6).
    if (!std::isfinite(e.death)) continue;
    if (e.child == infinity) continue;  // should not happen
    const int edge_id = static_cast<int>(edges.size());
    children[std::size_t(e.parent)].push_back(edge_id);
    edges.push_back(e);
  }

  // For each finite edge, optimal volume = descendants of child (incl. child).
  std::vector<VolumeOptimalCycleResult> results;
  results.reserve(edges.size());

  for (const auto& e : edges) {
    // A merge whose face and absorbed cell carry the SAME filtration value is
    // a zero-persistence pair: the cavity is born and closed at one instant, so
    // it is not a feature of the diagram and GUDHI does not report it either.
    // The merge itself stays in the tree above — it is a real link, and a
    // longer-lived pair's optimal volume may descend through it — but it emits
    // no volume-optimal cycle. Without this, an alpha complex returns one
    // "cycle" per n-simplex (507 on the 150-point sphere fixture, where the
    // diagram has exactly one finite H2 pair).
    if (!(e.death > e.birth)) continue;

    std::vector<int> volume_nodes;
    std::vector<int> stack = {e.child};
    std::vector<char> seen(n_cells.size(), 0);
    while (!stack.empty()) {
      const int u = stack.back();
      stack.pop_back();
      if (u < 0 || std::size_t(u) >= n_cells.size()) continue;
      if (seen[std::size_t(u)]) continue;
      seen[std::size_t(u)] = 1;
      volume_nodes.push_back(u);
      // Children in the merge tree: edges whose parent is u.
      for (int eid : children[std::size_t(u)]) {
        stack.push_back(edges[std::size_t(eid)].child);
      }
    }

    // Z_2 boundary of the volume: (n-1)-faces with odd incidence.
    std::map<std::vector<int>, int> face_parity;
    std::vector<std::vector<int>> volume_simplices;
    volume_simplices.reserve(volume_nodes.size());
    for (int node : volume_nodes) {
      volume_simplices.push_back(n_cells[std::size_t(node)].vertices);
      for (auto& face : facets_of(n_cells[std::size_t(node)].vertices)) {
        face_parity[face] ^= 1;
      }
    }
    std::vector<std::vector<int>> cycle_simplices;
    for (const auto& kv : face_parity) {
      if (kv.second & 1) cycle_simplices.push_back(kv.first);
    }

    VolumeOptimalCycleResult out;
    out.dimension = ambient_dim - 1;
    out.birth = e.birth;
    out.death = e.death;
    out.cycle_simplices = std::move(cycle_simplices);
    out.cycle_vertices = unique_sorted_vertices(out.cycle_simplices);
    out.volume_simplices = std::move(volume_simplices);
    out.found = !out.cycle_vertices.empty();
    out.method = "merge_tree";
    results.push_back(std::move(out));
  }

  std::stable_sort(results.begin(), results.end(),
            [](const VolumeOptimalCycleResult& a,
               const VolumeOptimalCycleResult& b) {
              if (a.birth != b.birth) return a.birth < b.birth;
              return a.death < b.death;
            });
  return results;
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

  const auto all = compute_volume_optimal_cycles_merge_tree(
      simplex_vertices, filtrations, ambient_dim);

  VolumeOptimalCycleResult best;
  double best_persist = -1.0;
  for (const auto& r : all) {
    if (std::fabs(r.birth - birth) <= time_tol &&
        std::fabs(r.death - death) <= time_tol) {
      const double p = r.death - r.birth;
      if (p > best_persist) {
        best_persist = p;
        best = r;
      }
    }
  }
  if (!best.found && best.method.empty()) {
    best.found = false;
    best.method = "merge_tree";
    best.dimension = ambient_dim - 1;
    best.birth = birth;
    best.death = death;
  }
  return best;
}

}  // namespace volume_optimal_reference
