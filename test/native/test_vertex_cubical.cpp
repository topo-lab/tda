// Independent native tests for the original vertex lower-star cubical core.
// The oracle below does not repeat the persistence algorithm: at every
// threshold it counts primal connected components and uses
//   chi = beta_0 - beta_1 = vertices - edges + squares
// for a planar cubical subcomplex.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <queue>
#include <tuple>
#include <vector>

#include "../../src/geom/vertex_cubical_persistence.hpp"
#include "tdd.hpp"

using tdageom::VertexCubicalPersistencePair;
using tdageom::compute_vertex_cubical_persistence_2d;

namespace {

using PairKey = std::tuple<int, double, double>;

std::vector<PairKey> keys(const std::vector<VertexCubicalPersistencePair>& pairs) {
  std::vector<PairKey> out;
  for (const auto& pair : pairs) {
    out.emplace_back(pair.dimension, pair.birth, pair.death);
  }
  std::sort(out.begin(), out.end());
  return out;
}

int alive(const std::vector<VertexCubicalPersistencePair>& pairs,
          int dimension, double threshold) {
  int count = 0;
  for (const auto& pair : pairs) {
    if (pair.dimension == dimension && pair.birth <= threshold &&
        threshold < pair.death) {
      ++count;
    }
  }
  return count;
}

std::pair<int, int> threshold_betti_oracle(const std::vector<double>& values,
                                           std::size_t rows,
                                           std::size_t cols,
                                           double threshold) {
  const std::size_t n = rows * cols;
  std::vector<unsigned char> active(n, 0);
  int vertices = 0;
  for (std::size_t i = 0; i < n; ++i) {
    active[i] = values[i] <= threshold;
    vertices += active[i];
  }

  int components = 0;
  std::vector<unsigned char> seen(n, 0);
  for (std::size_t start = 0; start < n; ++start) {
    if (!active[start] || seen[start]) continue;
    ++components;
    std::queue<std::size_t> queue;
    queue.push(start);
    seen[start] = 1;
    while (!queue.empty()) {
      const std::size_t here = queue.front();
      queue.pop();
      const std::size_t row = here / cols;
      const std::size_t col = here % cols;
      const std::size_t neighbors[4] = {
          row > 0 ? here - cols : n,
          row + 1 < rows ? here + cols : n,
          col > 0 ? here - 1 : n,
          col + 1 < cols ? here + 1 : n,
      };
      for (std::size_t next : neighbors) {
        if (next < n && active[next] && !seen[next]) {
          seen[next] = 1;
          queue.push(next);
        }
      }
    }
  }

  int edges = 0;
  for (std::size_t row = 0; row < rows; ++row) {
    for (std::size_t col = 0; col + 1 < cols; ++col) {
      const std::size_t a = row * cols + col;
      edges += active[a] && active[a + 1];
    }
  }
  for (std::size_t row = 0; row + 1 < rows; ++row) {
    for (std::size_t col = 0; col < cols; ++col) {
      const std::size_t a = row * cols + col;
      edges += active[a] && active[a + cols];
    }
  }

  int squares = 0;
  for (std::size_t row = 0; row + 1 < rows; ++row) {
    for (std::size_t col = 0; col + 1 < cols; ++col) {
      const std::size_t a = row * cols + col;
      squares += active[a] && active[a + 1] &&
                 active[a + cols] && active[a + cols + 1];
    }
  }
  const int euler = vertices - edges + squares;
  return {components, components - euler};
}

}  // namespace

TEST(constant_plateau_has_only_essential_h0) {
  const auto result = compute_vertex_cubical_persistence_2d(
      std::vector<double>(12, 7.0), 3, 4);
  const std::vector<PairKey> expected = {
      {0, 7.0, std::numeric_limits<double>::infinity()}};
  CHECK(keys(result) == expected);
}

TEST(diagonal_vertices_do_not_connect_early) {
  const auto result = compute_vertex_cubical_persistence_2d(
      {0, 2, 2, 1}, 2, 2);
  CHECK(keys(result) == std::vector<PairKey>({
      {0, 0.0, std::numeric_limits<double>::infinity()},
      {0, 1.0, 2.0},
  }));
}

TEST(delayed_center_has_one_h1_interval) {
  const auto result = compute_vertex_cubical_persistence_2d(
      {0, 0, 0, 0, 5, 0, 0, 0, 0}, 3, 3);
  CHECK(keys(result) == std::vector<PairKey>({
      {0, 0.0, std::numeric_limits<double>::infinity()},
      {1, 0.0, 5.0},
  }));
}

TEST(two_delayed_centers_preserve_h1_multiplicity) {
  std::vector<double> values(15, 0.0);
  values[6] = 3.0;
  values[8] = 5.0;
  const auto result = compute_vertex_cubical_persistence_2d(values, 3, 5);
  CHECK(keys(result) == std::vector<PairKey>({
      {0, 0.0, std::numeric_limits<double>::infinity()},
      {1, 0.0, 3.0},
      {1, 0.0, 5.0},
  }));
}

TEST(degenerate_one_dimensional_grid_has_no_h1) {
  const auto result = compute_vertex_cubical_persistence_2d(
      {0, 3, 1, 4, 2}, 1, 5);
  for (const auto& pair : result) CHECK(pair.dimension == 0);
}

TEST(random_tie_heavy_grids_match_component_and_euler_oracle) {
  std::uint32_t state = 42;
  for (std::size_t rows = 1; rows <= 8; ++rows) {
    for (std::size_t cols = 1; cols <= 9; ++cols) {
      for (int trial = 0; trial < 20; ++trial) {
        std::vector<double> values(rows * cols);
        for (double& value : values) {
          state = state * 1664525u + 1013904223u;
          value = static_cast<double>(state % 5u);
        }
        const auto result = compute_vertex_cubical_persistence_2d(
            values, rows, cols);
        for (int threshold = 0; threshold < 5; ++threshold) {
          const auto expected = threshold_betti_oracle(
              values, rows, cols, static_cast<double>(threshold));
          CHECK(alive(result, 0, threshold) == expected.first);
          CHECK(alive(result, 1, threshold) == expected.second);
        }
      }
    }
  }
}

TEST(rejects_invalid_input) {
  CHECK_THROWS(compute_vertex_cubical_persistence_2d({}, 0, 1));
  CHECK_THROWS(compute_vertex_cubical_persistence_2d({0}, 1, 2));
  CHECK_THROWS(compute_vertex_cubical_persistence_2d(
      {std::numeric_limits<double>::quiet_NaN()}, 1, 1));
}
