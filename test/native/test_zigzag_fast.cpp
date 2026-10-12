// Native TDD for zigzag_fast.hpp — the C++ FastZigzag conversion, here as the
// oracle of its Rust port (rust/tda-core/src/zigzag.rs), which the module runs.
//
// The oracles here are deliberately independent of any persistence code:
//
//   1. GUDHI's own documented example from gudhi/zigzag_persistence.h
//      ("Minimalistic example of usage"), with the bars its documentation
//      states. That pins the output convention — operation indices, essential
//      bars, dimensions — against a third party rather than against ourselves.
//   2. Hand-checked micro-filtrations, one per interval type of the read-back
//      rule (closed-open, closed-closed, open-closed, open-open), so a
//      regression in any single branch names itself.
//   3. A Betti-number oracle: for random zigzag filtrations, the number of
//      bars alive after operation t in each dimension must equal the Z/2 Betti
//      number of the complex present at t, computed here by boundary-matrix
//      rank with no persistence code involved. This is run at *every*
//      operation of every random filtration.
//   4. Invariance under reversing the ids inside every boundary.
//   5. Re-insertion of a removed id (the repetitive case that step 1 of the
//      conversion exists to handle).
//   6. The input contract (since 2026-10-05, when this became the only zigzag
//      path): an operation that does not describe a zigzag of cell complexes
//      is refused with a message naming it, instead of being read some way.
//      Failure list, written before the checks:
//        Z1 a face that is not in the complex when its coface is inserted
//        Z2 a cell inserted while it is already in the complex
//        Z3 a cell removed while one of its cofaces is still in it
//        Z4 a cell removed that is not in the complex
//        Z5 a vertex with faces, an edge without exactly two distinct
//           vertices, a cell with no face or a face listed twice, a face of
//           the wrong dimension, a negative dimension
//        Z6 a valid zigzag refused (every random filtration of r_betti passes)
#include <algorithm>
#include <array>
#include <iterator>
#include <limits>
#include <cstdint>
#include <map>
#include <random>
#include <set>
#include <string>
#include <vector>

#include "zigzag_fast.hpp"
#include "tdd.hpp"

namespace {

/// Mirrors the ZigzagOperation of src/persistent_cohomology.cpp.
struct Op {
  int op_type;  // 0 = insert, 1 = remove
  int cell_id;
  std::vector<int> boundary;
  int dimension;
};

Op ins(int id, std::vector<int> bnd, int dim) { return Op{0, id, std::move(bnd), dim}; }
Op rem(int id) { return Op{1, id, {}, 0}; }

using Bar = tda_zigzag_fast::Bar;

/// Canonical form: (dimension, birth, death) sorted, death -1 last.
std::vector<std::array<int, 3>> canon(std::vector<Bar> bars) {
  std::vector<std::array<int, 3>> out;
  out.reserve(bars.size());
  for (const Bar& b : bars) {
    out.push_back({b.dimension, b.birth_index,
                   b.death_index < 0 ? std::numeric_limits<int>::max() : b.death_index});
  }
  std::sort(out.begin(), out.end());
  return out;
}

std::string show(const std::vector<std::array<int, 3>>& bars) {
  std::string s;
  for (const auto& b : bars) {
    s += "(" + std::to_string(b[0]) + "," + std::to_string(b[1]) + "," +
         (b[2] == std::numeric_limits<int>::max() ? "inf" : std::to_string(b[2])) + ") ";
  }
  return s;
}

// ---------------------------------------------------------------------------
// Independent oracle: Z/2 Betti numbers of the complex present after op t
// ---------------------------------------------------------------------------

/// Rank over Z/2 of a matrix given as columns of row ids.
int rank_z2(std::vector<std::vector<int>> columns) {
  std::map<int, std::vector<int>> pivots;
  int rank = 0;
  for (auto& raw : columns) {
    std::vector<int> col = raw;
    std::sort(col.begin(), col.end());
    while (!col.empty()) {
      const int pivot = col.back();
      const auto it = pivots.find(pivot);
      if (it == pivots.end()) break;
      std::vector<int> merged;
      std::set_symmetric_difference(col.begin(), col.end(), it->second.begin(),
                                    it->second.end(), std::back_inserter(merged));
      col.swap(merged);
    }
    if (!col.empty()) {
      pivots[col.back()] = col;
      ++rank;
    }
  }
  return rank;
}

/// Betti numbers 0..max_dim of the cells present after operation t.
std::vector<int> betti_after(const std::vector<Op>& ops, std::size_t t, int max_dim) {
  std::map<int, std::pair<int, std::vector<int>>> present;  // id -> (dim, boundary)
  for (std::size_t i = 0; i <= t; ++i) {
    if (ops[i].op_type == 0) {
      present[ops[i].cell_id] = {ops[i].dimension, ops[i].boundary};
    } else {
      present.erase(ops[i].cell_id);
    }
  }
  std::vector<std::vector<std::vector<int>>> by_dim(static_cast<std::size_t>(max_dim) + 2);
  std::vector<int> count(static_cast<std::size_t>(max_dim) + 2, 0);
  for (const auto& kv : present) {
    const int d = kv.second.first;
    if (d <= max_dim + 1) {
      by_dim[static_cast<std::size_t>(d)].push_back(kv.second.second);
      ++count[static_cast<std::size_t>(d)];
    }
  }
  std::vector<int> ranks(static_cast<std::size_t>(max_dim) + 2, 0);
  for (std::size_t d = 1; d < by_dim.size(); ++d) ranks[d] = rank_z2(by_dim[d]);
  std::vector<int> betti(static_cast<std::size_t>(max_dim) + 1, 0);
  for (int d = 0; d <= max_dim; ++d) {
    betti[static_cast<std::size_t>(d)] =
        count[static_cast<std::size_t>(d)] - ranks[static_cast<std::size_t>(d)] -
        ranks[static_cast<std::size_t>(d) + 1];
  }
  return betti;
}

std::vector<int> alive_after(const std::vector<Bar>& bars, int t, int max_dim) {
  std::vector<int> counts(static_cast<std::size_t>(max_dim) + 1, 0);
  for (const Bar& b : bars) {
    if (b.dimension < 0 || b.dimension > max_dim) continue;
    const bool dead = b.death_index >= 0 && b.death_index <= t;
    if (b.birth_index <= t && !dead) ++counts[static_cast<std::size_t>(b.dimension)];
  }
  return counts;
}

// ---------------------------------------------------------------------------
// Random valid zigzag filtrations on a small flag complex
// ---------------------------------------------------------------------------

/// Builds a random zigzag on the flag complex (up to triangles) of a random
/// graph on `n` vertices. Cells are inserted and removed in an order that is
/// always a valid zigzag: a coface is never present without its faces.
std::vector<Op> random_zigzag(std::mt19937& rng, int n, int steps) {
  struct Cell {
    int id;
    int dim;
    std::vector<int> boundary;
    std::vector<int> faces;  // cell indices
  };
  std::vector<Cell> cells;
  std::map<std::pair<int, int>, int> edge_of;

  for (int v = 0; v < n; ++v) cells.push_back({v, 0, {}, {}});
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  int next_id = n;
  for (int a = 0; a < n; ++a) {
    for (int b = a + 1; b < n; ++b) {
      if (unit(rng) < 0.55) {
        edge_of[{a, b}] = static_cast<int>(cells.size());
        cells.push_back({next_id++, 1, {a, b}, {a, b}});
      }
    }
  }
  const std::size_t edges_end = cells.size();
  for (int a = 0; a < n; ++a) {
    for (int b = a + 1; b < n; ++b) {
      for (int c = b + 1; c < n; ++c) {
        const auto ab = edge_of.find({a, b});
        const auto ac = edge_of.find({a, c});
        const auto bc = edge_of.find({b, c});
        if (ab == edge_of.end() || ac == edge_of.end() || bc == edge_of.end()) continue;
        cells.push_back({next_id++, 2,
                         {cells[ab->second].id, cells[ac->second].id, cells[bc->second].id},
                         {ab->second, ac->second, bc->second}});
      }
    }
  }
  (void)edges_end;

  std::vector<char> live(cells.size(), 0);
  std::vector<std::vector<int>> cofaces(cells.size());
  for (std::size_t i = 0; i < cells.size(); ++i) {
    for (int f : cells[i].faces) cofaces[static_cast<std::size_t>(f)].push_back(static_cast<int>(i));
  }

  std::vector<Op> ops;
  std::uniform_int_distribution<std::size_t> pick(0, cells.size() - 1);
  for (int s = 0; s < steps; ++s) {
    const std::size_t i = pick(rng);
    if (!live[i]) {
      bool ok = true;
      for (int f : cells[i].faces) {
        if (!live[static_cast<std::size_t>(f)]) ok = false;
      }
      if (!ok) continue;
      live[i] = 1;
      ops.push_back(ins(cells[i].id, cells[i].boundary, cells[i].dim));
    } else {
      bool ok = true;
      for (int c : cofaces[i]) {
        if (live[static_cast<std::size_t>(c)]) ok = false;
      }
      if (!ok) continue;
      live[i] = 0;
      ops.push_back(rem(cells[i].id));
    }
  }
  return ops;
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

TEST(r_gudhi_example) {
  // gudhi/zigzag_persistence.h, "Minimalistic example of usage"; the bars are
  // the ones test/zigzag_differential.test.mjs pins for the shipped backend.
  const std::vector<Op> ops = {
      ins(0, {}, 0),     ins(1, {}, 0),     ins(2, {0, 1}, 1), ins(3, {}, 0),
      ins(4, {0, 3}, 1), ins(5, {1, 3}, 1), rem(4),            rem(2),
  };
  const auto got = canon(tda_zigzag_fast::compute(ops));
  const std::vector<std::array<int, 3>> want = {
      {0, 0, std::numeric_limits<int>::max()},
      {0, 1, 2},
      {0, 3, 4},
      {0, 7, std::numeric_limits<int>::max()},
      {1, 5, 6},
  };
  CHECK(got == want);
  if (got != want) std::printf("    got: %s\n    want: %s\n", show(got).c_str(), show(want).c_str());
}

TEST(r_closed_open) {
  // Two vertices then the edge that merges them.
  const std::vector<Op> ops = {ins(0, {}, 0), ins(1, {}, 0), ins(2, {0, 1}, 1)};
  const auto got = canon(tda_zigzag_fast::compute(ops));
  const std::vector<std::array<int, 3>> want = {
      {0, 0, std::numeric_limits<int>::max()},
      {0, 1, 2},
  };
  CHECK(got == want);
  if (got != want) std::printf("    got: %s\n", show(got).c_str());
}

TEST(r_closed_closed) {
  const std::vector<Op> ops = {ins(0, {}, 0), rem(0), ins(1, {}, 0)};
  const auto got = canon(tda_zigzag_fast::compute(ops));
  const std::vector<std::array<int, 3>> want = {
      {0, 0, 1},
      {0, 2, std::numeric_limits<int>::max()},
  };
  CHECK(got == want);
  if (got != want) std::printf("    got: %s\n", show(got).c_str());
}

TEST(r_open_closed) {
  // v0 v1 e01, then the edge goes (splitting) and then v1 goes.
  const std::vector<Op> ops = {ins(0, {}, 0), ins(1, {}, 0), ins(2, {0, 1}, 1), rem(2), rem(1)};
  const auto got = canon(tda_zigzag_fast::compute(ops));
  const std::vector<std::array<int, 3>> want = {
      {0, 0, std::numeric_limits<int>::max()},
      {0, 1, 2},
      {0, 3, 4},
  };
  CHECK(got == want);
  if (got != want) std::printf("    got: %s\n", show(got).c_str());
}

TEST(r_open_open) {
  // The edge is removed (the component splits) and put back under the same id.
  const std::vector<Op> ops = {ins(0, {}, 0), ins(1, {}, 0), ins(2, {0, 1}, 1), rem(2),
                               ins(2, {0, 1}, 1)};
  const auto got = canon(tda_zigzag_fast::compute(ops));
  const std::vector<std::array<int, 3>> want = {
      {0, 0, std::numeric_limits<int>::max()},
      {0, 1, 2},
      {0, 3, 4},
  };
  CHECK(got == want);
  if (got != want) std::printf("    got: %s\n", show(got).c_str());
}

TEST(r_h1) {
  // Triangle boundary: H1 appears with the last edge and dies when it goes.
  const std::vector<Op> ops = {ins(0, {}, 0),     ins(1, {}, 0),     ins(2, {}, 0),
                               ins(3, {0, 1}, 1), ins(4, {0, 2}, 1), ins(5, {1, 2}, 1),
                               rem(5)};
  const auto bars = tda_zigzag_fast::compute(ops);
  bool found = false;
  for (const Bar& b : bars) {
    if (b.dimension == 1) {
      CHECK(b.birth_index == 5 && b.death_index == 6);
      found = true;
    }
  }
  CHECK(found);
}

TEST(r_empty) {
  const std::vector<Op> ops;
  CHECK(tda_zigzag_fast::compute(ops).empty());
}

TEST(r_betti) {
  std::mt19937 rng(20260910u);
  int filtrations = 0;
  for (int trial = 0; trial < 24; ++trial) {
    const int n = 4 + static_cast<int>(rng() % 4);
    const std::vector<Op> ops = random_zigzag(rng, n, 90);
    if (ops.size() < 20) continue;
    bool has_removal = false;
    for (const Op& o : ops) {
      if (o.op_type == 1) has_removal = true;
    }
    if (!has_removal) continue;
    ++filtrations;
    const auto bars = tda_zigzag_fast::compute(ops);
    for (const Bar& b : bars) CHECK(b.dimension >= 0);
    for (std::size_t t = 0; t < ops.size(); ++t) {
      const auto want = betti_after(ops, t, 2);
      const auto got = alive_after(bars, static_cast<int>(t), 2);
      CHECK(got == want);
      if (got != want) {
        std::printf("    trial %d op %zu: alive [%d %d %d] betti [%d %d %d]\n", trial, t, got[0],
                    got[1], got[2], want[0], want[1], want[2]);
        break;
      }
    }
  }
  CHECK(filtrations >= 10);
}

TEST(r_reversed) {
  std::mt19937 rng(7u);
  for (int trial = 0; trial < 8; ++trial) {
    const std::vector<Op> ops = random_zigzag(rng, 6, 80);
    if (ops.size() < 20) continue;
    std::vector<Op> reversed = ops;
    for (Op& o : reversed) std::reverse(o.boundary.begin(), o.boundary.end());
    CHECK(canon(tda_zigzag_fast::compute(ops)) == canon(tda_zigzag_fast::compute(reversed)));
  }
}

TEST(r_repetitive) {
  // The repetitive case that step 1 of the conversion (non-repetitivity)
  // exists to handle: the same id cycles in and out four times.
  std::vector<Op> ops = {ins(0, {}, 0), ins(1, {}, 0)};
  for (int k = 0; k < 4; ++k) {
    ops.push_back(ins(2, {0, 1}, 1));
    ops.push_back(rem(2));
  }
  const auto bars = tda_zigzag_fast::compute(ops);
  for (std::size_t t = 0; t < ops.size(); ++t) {
    CHECK(alive_after(bars, static_cast<int>(t), 2) == betti_after(ops, t, 2));
  }
}

/// The message of the std::invalid_argument compute() throws, or "" if none.
std::string refusal(const std::vector<Op>& ops) {
  try {
    (void)tda_zigzag_fast::compute(ops);
  } catch (const std::invalid_argument& e) {
    return e.what();
  }
  return "";
}

bool contains(const std::string& text, const std::string& needle) {
  return text.find(needle) != std::string::npos;
}

TEST(r_contract_refusals) {
  // Z1: face 5 was never inserted; face 1 was removed before the edge came.
  CHECK(contains(refusal({ins(0, {}, 0), ins(1, {}, 0), ins(2, {0, 5}, 1)}),
                 "operation 2 inserts cell 2 with the face 5, which is not in the complex"));
  CHECK(contains(refusal({ins(0, {}, 0), ins(1, {}, 0), rem(1), ins(2, {0, 1}, 1)}),
                 "operation 3 inserts cell 2 with the face 1, which is not in the complex"));
  // Z2
  CHECK(contains(refusal({ins(0, {}, 0), ins(0, {}, 0)}),
                 "operation 1 inserts cell 0, which is already in the complex"));
  // Z3
  CHECK(contains(refusal({ins(0, {}, 0), ins(1, {}, 0), ins(2, {0, 1}, 1), rem(0)}),
                 "operation 3 removes cell 0 while its coface 2 is still in the complex"));
  // Z4
  CHECK(contains(refusal({ins(0, {}, 0), rem(3)}), "operation 1 removes cell 3, which is not in the complex"));
  CHECK(contains(refusal({ins(0, {}, 0), rem(0), rem(0)}), "operation 2 removes cell 0, which is not in the complex"));
  // Z5
  CHECK(contains(refusal({ins(0, {}, 0), ins(1, {0}, 0)}), "operation 1 inserts the vertex 1 with faces"));
  CHECK(contains(refusal({ins(0, {}, 0), ins(1, {0}, 1)}), "operation 1 inserts the edge 1 with 1 face"));
  CHECK(contains(refusal({ins(0, {}, 0), ins(1, {0, 0}, 1)}), "lists the face 0 twice"));
  CHECK(contains(refusal({ins(0, {}, 0), ins(1, {}, 0), ins(2, {0, 1}, 2)}),
                 "operation 2 inserts cell 2 of dimension 2 with the face 0 of dimension 0"));
  CHECK(contains(refusal({ins(0, {}, 0), ins(1, {}, 2)}), "operation 1 inserts cell 1 of dimension 2 with no face"));
  CHECK(contains(refusal({ins(0, {}, -1)}), "operation 0 inserts cell 0 of dimension -1"));
  // Z6: a cell may come back after it left, and a coface may leave first.
  CHECK(refusal({ins(0, {}, 0), ins(1, {}, 0), ins(2, {0, 1}, 1), rem(2), rem(1), ins(1, {}, 0), ins(2, {1, 0}, 1)}).empty());
}

}  // namespace
