// MIT License
//
// Original implementation of 2D cubical persistence for vertex lower-star
// (V-) filtrations.  The design follows the dual-union-find observation in
// Le Breton, "Fast Cubical Persistent Homology on 2D and 3D Images via
// Union-Find, Pruning, and Lookup Tables", arXiv:2606.04801, Sections 3.1 and
// 4.1.  It does not use the authors' source code or lookup-table artifacts.
//
// This first, deliberately small implementation establishes the mathematical
// and public-API baseline: H0 is computed on the primal grid graph and H1 on
// the planar dual graph.  Both sweeps retain only positive-persistence pairs.
// Paper-specific local pruning and generated lookup tables can be added later
// without changing this contract.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace tdageom {

struct VertexCubicalPersistencePair {
  int dimension = 0;
  double birth = 0.0;
  double death = 0.0;
};

namespace vertex_cubical_detail {

inline std::size_t checked_grid_size(std::size_t rows, std::size_t cols) {
  if (rows == 0 || cols == 0) {
    throw std::invalid_argument("Vertex cubical grid dimensions must be positive");
  }
  if (rows > std::numeric_limits<std::size_t>::max() / cols) {
    throw std::overflow_error("Vertex cubical grid dimensions overflow size_t");
  }
  return rows * cols;
}

struct BirthKey {
  double value = 0.0;
  std::size_t tie = 0;
};

inline bool older_ascending(const BirthKey& a, const BirthKey& b) {
  return a.value < b.value || (a.value == b.value && a.tie < b.tie);
}

inline bool older_descending(const BirthKey& a, const BirthKey& b) {
  return a.value > b.value || (a.value == b.value && a.tie > b.tie);
}

// Union-by-size controls tree depth while BirthKey independently records the
// elder component.  unite() returns the component killed by the merge.
class ElderUnionFind {
 public:
  explicit ElderUnionFind(std::vector<BirthKey> births)
      : parent_(births.size()), size_(births.size(), 1), birth_(std::move(births)) {
    std::iota(parent_.begin(), parent_.end(), std::size_t{0});
  }

  std::size_t find(std::size_t x) {
    while (parent_[x] != x) {
      parent_[x] = parent_[parent_[x]];
      x = parent_[x];
    }
    return x;
  }

  template <typename Older>
  bool unite(std::size_t a, std::size_t b, Older older, BirthKey& killed) {
    std::size_t ra = find(a);
    std::size_t rb = find(b);
    if (ra == rb) return false;

    const BirthKey survivor = older(birth_[ra], birth_[rb]) ? birth_[ra] : birth_[rb];
    killed = older(birth_[ra], birth_[rb]) ? birth_[rb] : birth_[ra];

    if (size_[ra] < size_[rb]) std::swap(ra, rb);
    parent_[rb] = ra;
    size_[ra] += size_[rb];
    birth_[ra] = survivor;
    return true;
  }

 private:
  std::vector<std::size_t> parent_;
  std::vector<std::size_t> size_;
  std::vector<BirthKey> birth_;
};

enum class EdgeAxis { horizontal, vertical };

struct GridEdge {
  std::size_t a = 0;
  std::size_t b = 0;
  double filtration = 0.0;
  std::size_t tie = 0;
  EdgeAxis axis = EdgeAxis::horizontal;
  std::size_t row = 0;
  std::size_t col = 0;
};

inline std::vector<GridEdge> build_edges(const std::vector<double>& values,
                                         std::size_t rows,
                                         std::size_t cols) {
  const std::size_t horizontal = rows * (cols - 1);
  const std::size_t vertical = (rows - 1) * cols;
  if (horizontal > std::numeric_limits<std::size_t>::max() - vertical) {
    throw std::overflow_error("Vertex cubical edge count overflows size_t");
  }
  std::vector<GridEdge> edges;
  edges.reserve(horizontal + vertical);
  std::size_t tie = 0;

  for (std::size_t row = 0; row < rows; ++row) {
    for (std::size_t col = 0; col + 1 < cols; ++col) {
      const std::size_t a = row * cols + col;
      const std::size_t b = a + 1;
      edges.push_back({a, b, std::max(values[a], values[b]), tie++,
                       EdgeAxis::horizontal, row, col});
    }
  }
  for (std::size_t row = 0; row + 1 < rows; ++row) {
    for (std::size_t col = 0; col < cols; ++col) {
      const std::size_t a = row * cols + col;
      const std::size_t b = a + cols;
      edges.push_back({a, b, std::max(values[a], values[b]), tie++,
                       EdgeAxis::vertical, row, col});
    }
  }

  std::sort(edges.begin(), edges.end(), [](const GridEdge& a, const GridEdge& b) {
    return a.filtration < b.filtration ||
           (a.filtration == b.filtration && a.tie < b.tie);
  });
  return edges;
}

inline std::size_t square_id(std::size_t row, std::size_t col,
                             std::size_t cols) {
  return row * (cols - 1) + col;
}

inline std::pair<std::size_t, std::size_t> incident_dual_vertices(
    const GridEdge& edge, std::size_t rows, std::size_t cols,
    std::size_t outside) {
  std::size_t first = outside;
  std::size_t second = outside;
  if (edge.axis == EdgeAxis::horizontal) {
    if (edge.row > 0) {
      first = square_id(edge.row - 1, edge.col, cols);
    }
    if (edge.row + 1 < rows) {
      if (first == outside) first = square_id(edge.row, edge.col, cols);
      else second = square_id(edge.row, edge.col, cols);
    }
  } else {
    if (edge.col > 0) {
      first = square_id(edge.row, edge.col - 1, cols);
    }
    if (edge.col + 1 < cols) {
      if (first == outside) first = square_id(edge.row, edge.col, cols);
      else second = square_id(edge.row, edge.col, cols);
    }
  }
  return {first, second};
}

}  // namespace vertex_cubical_detail

inline std::vector<VertexCubicalPersistencePair>
compute_vertex_cubical_persistence_2d(const std::vector<double>& values,
                                      std::size_t rows,
                                      std::size_t cols) {
  using namespace vertex_cubical_detail;
  const std::size_t vertex_count = checked_grid_size(rows, cols);
  if (values.size() != vertex_count) {
    throw std::invalid_argument(
        "Vertex cubical data size " + std::to_string(values.size()) +
        " does not match rows*cols " + std::to_string(vertex_count));
  }
  for (double value : values) {
    if (!std::isfinite(value)) {
      throw std::invalid_argument("Vertex cubical filtration values must be finite");
    }
  }

  const std::vector<GridEdge> edges = build_edges(values, rows, cols);
  std::vector<VertexCubicalPersistencePair> pairs;

  // Primal ascending sweep: Kruskal's elder rule computes H0 persistence.
  std::vector<BirthKey> vertex_births;
  vertex_births.reserve(vertex_count);
  for (std::size_t vertex = 0; vertex < vertex_count; ++vertex) {
    vertex_births.push_back({values[vertex], vertex});
  }
  ElderUnionFind primal(std::move(vertex_births));
  std::vector<bool> h0_negative(edges.size(), false);
  for (const GridEdge& edge : edges) {
    BirthKey killed;
    if (primal.unite(edge.a, edge.b, older_ascending, killed)) {
      h0_negative[edge.tie] = true;
      if (edge.filtration > killed.value) {
        pairs.push_back({0, killed.value, edge.filtration});
      }
    }
  }
  const double minimum = *std::min_element(values.begin(), values.end());
  pairs.push_back({0, minimum, std::numeric_limits<double>::infinity()});

  // Descending sweep on the planar dual.  Squares are dual vertices and every
  // boundary edge meets a distinguished outside vertex born at +infinity.
  // A merge kills the younger superlevel component; duality turns that into
  // an H1 interval [primal-edge filtration, square filtration).
  if (rows >= 2 && cols >= 2) {
    const std::size_t square_count = (rows - 1) * (cols - 1);
    if (square_count == std::numeric_limits<std::size_t>::max()) {
      throw std::overflow_error("Vertex cubical dual size overflows size_t");
    }
    const std::size_t outside = square_count;
    std::vector<BirthKey> square_births;
    square_births.reserve(square_count + 1);
    for (std::size_t row = 0; row + 1 < rows; ++row) {
      for (std::size_t col = 0; col + 1 < cols; ++col) {
        const std::size_t top_left = row * cols + col;
        const double filtration = std::max(
            std::max(values[top_left], values[top_left + 1]),
            std::max(values[top_left + cols], values[top_left + cols + 1]));
        square_births.push_back({filtration, square_births.size()});
      }
    }
    square_births.push_back(
        {std::numeric_limits<double>::infinity(), square_count});
    ElderUnionFind dual(std::move(square_births));

    for (auto it = edges.rbegin(); it != edges.rend(); ++it) {
      // A primal H0-negative edge is dual-positive, so it cannot merge dual
      // components.  Skipping it is the paper's cross-pruning step (§4.1).
      if (h0_negative[it->tie]) continue;
      const auto [a, b] = incident_dual_vertices(*it, rows, cols, outside);
      if (a == outside && b == outside) continue;
      BirthKey killed;
      if (dual.unite(a, b, older_descending, killed) &&
          killed.value > it->filtration && std::isfinite(killed.value)) {
        pairs.push_back({1, it->filtration, killed.value});
      }
    }
  }

  std::sort(pairs.begin(), pairs.end(), [](const auto& a, const auto& b) {
    if (a.dimension != b.dimension) return a.dimension < b.dimension;
    if (a.birth != b.birth) return a.birth < b.birth;
    return a.death < b.death;
  });
  return pairs;
}

}  // namespace tdageom
