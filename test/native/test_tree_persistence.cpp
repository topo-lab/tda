// Persistence of an arbitrary simplex tree by the twist reducer
// (src/geom/simplex_tree_view.hpp over src/geom/twist_persistence.hpp)
// against GUDHI's own Persistent_cohomology on the same tree: the code that
// computePersistence, persistenceFlat, the Betti functions and every
// builder's Pipeline / Handle ran before 2026-10-05. Needs GUDHI and Boost
// headers (run.sh finds them).
//
// FAILURE LIST, written before the adapter:
//  T1  a facet listed in another order than GUDHI's boundary order, so the
//      Z/p signs or the H0 endpoints are wrong ........ random lists, fields
//  T2  keys not equal to the filtration positions GUDHI assigns, so the H0
//      transcription (whose essential order follows an unordered_map keyed by
//      them) lists essential classes in another order .... several components
//  T3  the filtration order not GUDHI's on ties: value, then reverse
//      lexicographic order of the decreasing vertex lists; -0 equal to +0;
//      +/-Infinity ......................................... tie-heavy lists
//  T4  closure: insert_simplex_and_subfaces implies faces at the minimum over
//      the listed simplices containing them; unsorted, repeated vertices,
//      duplicates, negative and large ids ...................... random lists
//  T5  zero-length pairs kept, or a pair at +Infinity mishandled ... infinite values
//  T6  fields: Z/2, Z/3, Z/5, Z/7, Z/11, Z/46337; torsion (RP^2) ........ all
//  T7  calling twice on one tree (a held complex) gives the same pairs ...... repeat
//  T8  NaN refused before the tree is sorted (the sort has no order for it) . nan
//  T9  an empty tree gives no pairs; a vertex-only tree its components .... small
//  T10 the cohomology reduction (persistence_diagram_cohomology, chosen by
//      persistence_diagram_auto when the top dimension outnumbers the one
//      below, as in a truncated flag complex) pairs, values and order exactly
//      as the homology reduction and GUDHI; clearing from below, apparent
//      pairs, the top dimension without reduction ..... every test, all three
//  T11 the dispatch: a Rips 2-skeleton takes cohomology, a sparse complex
//      homology; either way the same output .................. dispatch test
#include "tdd.hpp"

#include "../../src/geom/simplex_tree_view.hpp"
#include "../../src/geom/twist_persistence.hpp"

#include <gudhi/Persistent_cohomology.h>
#include <gudhi/Simplex_tree.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using ST = Gudhi::Simplex_tree<>;
using PCoh = Gudhi::persistent_cohomology::Persistent_cohomology<
    ST, Gudhi::persistent_cohomology::Field_Zp>;
constexpr double kInf = std::numeric_limits<double>::infinity();

// What the wasm module returned before: GUDHI with persistence_dim_max, pairs
// listed by intervals_in_dimension(0..dimension).
std::vector<tdageom::DiagramPair> gudhi_pairs(ST& st, int field) {
  PCoh p(st, true);
  p.init_coefficients(field);
  p.compute_persistent_cohomology();
  std::vector<tdageom::DiagramPair> out;
  for (int d = 0; d <= st.dimension(); ++d)
    for (const auto& iv : p.intervals_in_dimension(d)) out.push_back({d, std::get<0>(iv), std::get<1>(iv)});
  return out;
}

bool same_pairs(const std::vector<tdageom::DiagramPair>& a,
                const std::vector<tdageom::DiagramPair>& b, std::string& why) {
  if (a.size() != b.size()) {
    why = "pair counts " + std::to_string(a.size()) + " vs " + std::to_string(b.size());
    return false;
  }
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (a[i].dimension != b[i].dimension || std::memcmp(&a[i].birth, &b[i].birth, sizeof(double)) != 0 ||
        std::memcmp(&a[i].death, &b[i].death, sizeof(double)) != 0) {
      why = "pair " + std::to_string(i) + ": (" + std::to_string(a[i].dimension) + ", " +
            std::to_string(a[i].birth) + ", " + std::to_string(a[i].death) + ") vs (" +
            std::to_string(b[i].dimension) + ", " + std::to_string(b[i].birth) + ", " +
            std::to_string(b[i].death) + ")";
      return false;
    }
  }
  return true;
}

struct Listed {
  std::vector<int> vertices;
  double value;
};

ST tree_of(const std::vector<Listed>& list) {
  ST st;
  for (const auto& s : list) st.insert_simplex_and_subfaces(s.vertices, s.value);
  return st;
}

// Random simplex lists: `n` vertex labels drawn from `labels`, simplices of
// 1..max_size vertices (unsorted, sometimes with a repeated vertex), values
// from a small set (ties) or continuous, sometimes signed zeros and
// infinities. Not closed: faces are implied.
std::vector<Listed> random_list(std::mt19937_64& rng, const std::vector<int>& labels, int count,
                                int max_size, bool ties) {
  std::uniform_int_distribution<std::size_t> pick(0, labels.size() - 1);
  std::uniform_int_distribution<int> size(1, max_size);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::vector<Listed> out;
  for (int k = 0; k < count; ++k) {
    Listed s;
    const int m = size(rng);
    for (int j = 0; j < m; ++j) s.vertices.push_back(labels[pick(rng)]);
    if (unit(rng) < 0.1 && !s.vertices.empty()) s.vertices.push_back(s.vertices.front());  // repeated
    const double u = unit(rng);
    if (ties) {
      static const double levels[] = {-0.0, 0.0, 0.25, 0.5, 0.5, 1.0, 2.0};
      s.value = levels[std::size_t(u * 7) % 7];
    } else {
      s.value = u;
    }
    if (unit(rng) < 0.02) s.value = kInf;
    if (unit(rng) < 0.01) s.value = -kInf;
    out.push_back(std::move(s));
  }
  return out;
}

}  // namespace

TEST(random_lists_match_gudhi_on_every_field) {
  std::mt19937_64 rng(20261005);
  const int fields[] = {2, 3, 5, 7, 11, 46337};
  int compared = 0;
  for (int trial = 0; trial < 400; ++trial) {
    std::vector<int> labels;
    const int n = 4 + trial % 9;
    for (int v = 0; v < n; ++v) {
      // dense ids, negative ids, and ids near the int limits
      const int kind = trial % 3;
      labels.push_back(kind == 0 ? v : kind == 1 ? (v % 2 == 0 ? v : -(v + 2)) : 2147483647 - 3 * v);
    }
    const auto list = random_list(rng, labels, 6 + trial % 30, 2 + trial % 4, trial % 2 == 0);
    for (int field : fields) {
      // GUDHI's Field_Zp::init searches every inverse (O(p^2): 2 s for
      // 46337 under ASan), so the largest prime runs on every 40th trial.
      if (field == 46337 && trial % 40 != 0) continue;
      ST a = tree_of(list);
      ST b = tree_of(list);
      const auto want = gudhi_pairs(a, field);
      const auto cx = tdageom::filtered_complex_of(b);
      std::string why;
      for (int method = 0; method < 3; ++method) {
        const auto got = method == 0   ? tdageom::persistence_diagram(cx, field)
                         : method == 1 ? tdageom::persistence_diagram_cohomology(cx, field)
                                       : tdageom::persistence_diagram_auto(cx, field);
        if (!same_pairs(got, want, why)) {
          std::printf("  trial %d field %d method %d: %s\n", trial, field, method, why.c_str());
          CHECK(false);
          return;
        }
      }
      ++compared;
    }
  }
  CHECK(compared == 400 * 5 + 10);
}

TEST(rp2_torsion_and_disjoint_components) {
  const int tris[10][3] = {{0, 1, 2}, {0, 2, 3}, {0, 3, 4}, {0, 4, 5}, {0, 5, 1},
                           {1, 2, 4}, {2, 3, 5}, {3, 4, 1}, {4, 5, 2}, {5, 1, 3}};
  for (bool at_once : {false, true}) {
    std::vector<Listed> list;
    for (int i = 0; i < 10; ++i) list.push_back({{tris[i][0], tris[i][1], tris[i][2]}, at_once ? 0.0 : 1.0 + i / 10.0});
    // two more components and an open loop
    list.push_back({{20, 21}, 3});
    list.push_back({{21, 22}, 3});
    list.push_back({{20, 22}, 4});
    list.push_back({{30}, 5});
    for (int field : {2, 3, 46337}) {
      ST a = tree_of(list);
      ST b = tree_of(list);
      std::string why;
      const auto want = gudhi_pairs(a, field);
      const auto cx = tdageom::filtered_complex_of(b);
      CHECK(same_pairs(tdageom::persistence_diagram(cx, field), want, why));
      CHECK(same_pairs(tdageom::persistence_diagram_cohomology(cx, field), want, why));
    }
  }
}

TEST(a_held_tree_gives_the_same_pairs_twice) {
  std::mt19937_64 rng(7);
  std::vector<int> labels{0, 1, 2, 3, 4, 5, 6, 7};
  ST st = tree_of(random_list(rng, labels, 40, 4, true));
  const auto first = tdageom::persistence_diagram(tdageom::filtered_complex_of(st), 3);
  const auto second = tdageom::persistence_diagram(tdageom::filtered_complex_of(st), 3);
  std::string why;
  CHECK(same_pairs(first, second, why));
  std::mt19937_64 again(7);
  ST ref = tree_of(random_list(again, labels, 40, 4, true));
  CHECK(same_pairs(first, gudhi_pairs(ref, 3), why));
}

TEST(nan_is_refused_before_the_sort) {
  ST st;
  st.insert_simplex_and_subfaces(std::vector<int>{0, 1}, 1.0);
  st.insert_simplex_and_subfaces(std::vector<int>{2}, std::numeric_limits<double>::quiet_NaN());
  bool threw = false;
  try {
    (void)tdageom::filtered_complex_of(st);
  } catch (const std::invalid_argument& e) {
    threw = std::string(e.what()) == "a filtration value is NaN";
  }
  CHECK(threw);
}

TEST(empty_and_vertex_only_trees) {
  ST empty;
  CHECK(tdageom::persistence_diagram(tdageom::filtered_complex_of(empty), 2).empty());
  std::vector<Listed> vertices{{{3}, 0.5}, {{1}, 0.25}, {{7}, 0.25}};
  ST a = tree_of(vertices);
  ST b = tree_of(vertices);
  std::string why;
  CHECK(same_pairs(tdageom::persistence_diagram(tdageom::filtered_complex_of(b), 2), gudhi_pairs(a, 2), why));
}

TEST(flag_complexes_dispatch_to_cohomology_with_the_same_pairs) {
  // A complete 2-skeleton on 30 points with random edge lengths (a Rips
  // 2-skeleton: triangles outnumber edges 4060 to 435), and a sparse
  // complex where they do not.
  std::mt19937_64 rng(30);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  ST flag;
  const int n = 30;
  std::vector<double> length(n * n);
  for (int i = 0; i < n; ++i) {
    flag.insert_simplex(std::vector<int>{i}, 0.0);
    for (int j = i + 1; j < n; ++j) length[i * n + j] = std::floor(unit(rng) * 50) / 10;  // ties
  }
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j) flag.insert_simplex(std::vector<int>{i, j}, length[i * n + j]);
  flag.expansion(2);
  const auto cx = tdageom::filtered_complex_of(flag);
  CHECK(tdageom::detail_twist::top_outnumbers_below(cx));
  for (int field : {2, 5}) {
    ST ref = flag;
    std::string why;
    const auto want = gudhi_pairs(ref, field);
    CHECK(same_pairs(tdageom::persistence_diagram_auto(cx, field), want, why));
    CHECK(same_pairs(tdageom::persistence_diagram(cx, field), want, why));
  }
  std::vector<Listed> sparse{{{0, 1, 2}, 1}, {{2, 3}, 2}, {{3, 4}, 3}, {{4, 5}, 4}, {{5, 0}, 5}};
  ST s = tree_of(sparse);
  CHECK(!tdageom::detail_twist::top_outnumbers_below(tdageom::filtered_complex_of(s)));
}
