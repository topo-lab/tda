// The C++ reducer (twist_persistence.hpp, here as the oracle of its Rust
// port, rust/tda-core/src/persistence, which the module runs) against GUDHI's
// Persistent_cohomology on the same simplex trees: GUDHI as a development-time
// oracle only (the module links no GUDHI since 2026-10-05; this test is skipped
// where GUDHI's and Boost's headers are not installed, as in CI). The tree is
// read in its own filtration order by filtered_complex_of below (the adapter
// the module used while builders still went through GUDHI's tree), so both
// sides pair the same index filtration: the same pairs above dimension 0, in
// the same order; dimension 0 as a multiset (see same_pairs). Every output is
// also checked against a plain column reduction of the same index filtration,
// simplex identities included (reference_pairs), which pins the elder rule.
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
//  T6  fields: Z/2, Z/3, Z/5, Z/7, Z/11, Z/46337, Z/(2^31 - 1); torsion (RP^2) all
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

#include "twist_persistence.hpp"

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
#include <utility>
#include <vector>

namespace {

// A simplex tree as the reducer reads a filtered complex: GUDHI's filtration
// order (filtration_simplex_range), keys = positions in it, facets in GUDHI's
// boundary order (facet j omits the j-th largest vertex), as keys. NaN is
// refused before the tree sorts (with it the sort has no order).
template <class SimplexTree>
tdageom::FilteredComplex filtered_complex_of(SimplexTree& simplex_tree) {
  for (auto sh : simplex_tree.complex_simplex_range()) {
    if (std::isnan(simplex_tree.filtration(sh))) throw std::invalid_argument("a filtration value is NaN");
  }
  const auto& range = simplex_tree.filtration_simplex_range();
  tdageom::FilteredComplex cx;
  std::uint32_t key = 0;
  for (auto sh : range) simplex_tree.assign_key(sh, key++);
  cx.facet_offsets.push_back(0);
  for (auto sh : range) {
    const int d = simplex_tree.dimension(sh);
    cx.dimensions.push_back(static_cast<std::uint8_t>(d));
    cx.values.push_back(simplex_tree.filtration(sh));
    if (d > 0) {
      for (auto facet : simplex_tree.boundary_simplex_range(sh)) {
        cx.facets.push_back(static_cast<std::uint32_t>(simplex_tree.key(facet)));
      }
    }
    cx.facet_offsets.push_back(static_cast<std::uint32_t>(cx.facets.size()));
  }
  return cx;
}

// The pairing of the index filtration by the plain column reduction over
// Z/p (no clearing, no twist, no union-find), as (birth, death) cell indices
// with death = kNoSimplex for an essential class; pairs of length zero left
// out, as the reducer leaves them out.
std::vector<std::pair<std::uint32_t, std::uint32_t>> reference_pairs(const tdageom::FilteredComplex& cx,
                                                                    std::uint32_t p) {
  const std::uint32_t n = cx.size();
  std::vector<std::vector<std::pair<std::uint32_t, std::uint32_t>>> col(n);  // (row, coefficient), rows ascending
  std::vector<std::uint32_t> owner(n, tdageom::kNoSimplex);
  std::vector<char> killed(n, 0);
  const auto inv = [p](std::uint32_t a) {
    std::uint64_t r = 1, b = a, e = p - 2;
    while (e) {
      if (e & 1) r = r * b % p;
      b = b * b % p;
      e >>= 1;
    }
    return static_cast<std::uint32_t>(r);
  };
  std::vector<std::pair<std::uint32_t, std::uint32_t>> out;
  for (std::uint32_t k = 0; k < n; ++k) {
    std::vector<std::uint32_t> f(cx.facets.begin() + cx.facet_offsets[k], cx.facets.begin() + cx.facet_offsets[k + 1]);
    std::vector<std::pair<std::uint32_t, std::uint32_t>> c;
    for (std::size_t j = 0; j < f.size(); ++j) c.push_back({f[j], j % 2 == 0 ? 1u : p - 1});
    std::sort(c.begin(), c.end());
    while (!c.empty() && owner[c.back().first] != tdageom::kNoSimplex) {
      const auto& o = col[owner[c.back().first]];
      const std::uint32_t factor = static_cast<std::uint32_t>(std::uint64_t(p - c.back().second) * inv(o.back().second) % p);
      std::vector<std::pair<std::uint32_t, std::uint32_t>> m;
      std::size_t i = 0, j = 0;
      while (i < c.size() || j < o.size()) {
        if (j == o.size() || (i < c.size() && c[i].first < o[j].first)) m.push_back(c[i++]);
        else if (i == c.size() || o[j].first < c[i].first) {
          m.push_back({o[j].first, static_cast<std::uint32_t>(std::uint64_t(factor) * o[j].second % p)});
          ++j;
        } else {
          const std::uint32_t v = static_cast<std::uint32_t>((c[i].second + std::uint64_t(factor) * o[j].second) % p);
          if (v != 0) m.push_back({c[i].first, v});
          ++i;
          ++j;
        }
      }
      c.swap(m);
    }
    if (!c.empty()) {
      owner[c.back().first] = k;
      killed[c.back().first] = 1;
      if (cx.value(k) - cx.value(c.back().first) > 0) out.push_back({c.back().first, k});
    }
    col[k] = std::move(c);
  }
  for (std::uint32_t k = 0; k < n; ++k) {
    if (col[k].empty() && !killed[k]) out.push_back({k, tdageom::kNoSimplex});
  }
  std::sort(out.begin(), out.end());
  return out;
}

bool same_pairing(const std::vector<tdageom::DiagramPair>& got, const tdageom::FilteredComplex& cx,
                  std::uint32_t p) {
  std::vector<std::pair<std::uint32_t, std::uint32_t>> ours;
  for (const auto& q : got) ours.push_back({q.birth_simplex, q.death_simplex});
  std::sort(ours.begin(), ours.end());
  return ours == reference_pairs(cx, p);
}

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

// The same diagram: in dimensions >= 1 the same pairs in the same order,
// every bit (the reducer and GUDHI pair the same index filtration and list
// those pairs alike); in dimension 0 the same multiset, -0 read as +0. Since
// 2026-10-05 dimension 0 is the elder rule in the reducer's documented order
// (finite pairs by death edge, essential classes by birth vertex), not
// GUDHI's union-find order, and on a tie between -0 and +0 the older of two
// equal values can be the other zero.
bool same_pairs(const std::vector<tdageom::DiagramPair>& a,
                const std::vector<tdageom::DiagramPair>& b, std::string& why) {
  if (a.size() != b.size()) {
    why = "pair counts " + std::to_string(a.size()) + " vs " + std::to_string(b.size());
    return false;
  }
  const auto zero = [](double x) { return x == 0 ? 0.0 : x; };
  std::vector<std::pair<double, double>> h0a, h0b;
  std::vector<tdageom::DiagramPair> ra, rb;
  for (const auto& p : a) {
    if (p.dimension == 0) h0a.push_back({zero(p.birth), zero(p.death)});
    else ra.push_back(p);
  }
  for (const auto& p : b) {
    if (p.dimension == 0) h0b.push_back({zero(p.birth), zero(p.death)});
    else rb.push_back(p);
  }
  std::sort(h0a.begin(), h0a.end());
  std::sort(h0b.begin(), h0b.end());
  if (h0a != h0b) {
    why = "H0 multisets differ (" + std::to_string(h0a.size()) + " vs " + std::to_string(h0b.size()) + " pairs)";
    return false;
  }
  if (ra.size() != rb.size()) {
    why = "pair counts above dimension 0: " + std::to_string(ra.size()) + " vs " + std::to_string(rb.size());
    return false;
  }
  for (std::size_t i = 0; i < ra.size(); ++i) {
    if (ra[i].dimension != rb[i].dimension || std::memcmp(&ra[i].birth, &rb[i].birth, sizeof(double)) != 0 ||
        std::memcmp(&ra[i].death, &rb[i].death, sizeof(double)) != 0) {
      why = "pair " + std::to_string(i) + " above dimension 0: (" + std::to_string(ra[i].dimension) + ", " +
            std::to_string(ra[i].birth) + ", " + std::to_string(ra[i].death) + ") vs (" +
            std::to_string(rb[i].dimension) + ", " + std::to_string(rb[i].birth) + ", " +
            std::to_string(rb[i].death) + ")";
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
      const auto cx = filtered_complex_of(b);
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
        if (field != 46337 && !same_pairing(got, cx, static_cast<std::uint32_t>(field))) {
          std::printf("  trial %d field %d method %d: not the pairing of the index filtration\n", trial, field, method);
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
      const auto cx = filtered_complex_of(b);
      CHECK(same_pairs(tdageom::persistence_diagram(cx, field), want, why));
      CHECK(same_pairs(tdageom::persistence_diagram_cohomology(cx, field), want, why));
    }
    // The largest field, 2^31 - 1, past GUDHI's limit: the torsion of RP^2 is
    // 2-torsion only, so every odd prime gives GUDHI's Z/3 diagram.
    {
      ST a = tree_of(list);
      ST b = tree_of(list);
      std::string why;
      const auto want = gudhi_pairs(a, 3);
      const auto cx = filtered_complex_of(b);
      CHECK(same_pairs(tdageom::persistence_diagram(cx, 2147483647), want, why));
      CHECK(same_pairs(tdageom::persistence_diagram_cohomology(cx, 2147483647), want, why));
      CHECK(same_pairs(tdageom::persistence_diagram_auto(cx, 2147483647), want, why));
    }
  }
}

TEST(a_held_tree_gives_the_same_pairs_twice) {
  std::mt19937_64 rng(7);
  std::vector<int> labels{0, 1, 2, 3, 4, 5, 6, 7};
  ST st = tree_of(random_list(rng, labels, 40, 4, true));
  const auto first = tdageom::persistence_diagram(filtered_complex_of(st), 3);
  const auto second = tdageom::persistence_diagram(filtered_complex_of(st), 3);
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
    (void)filtered_complex_of(st);
  } catch (const std::invalid_argument& e) {
    threw = std::string(e.what()) == "a filtration value is NaN";
  }
  CHECK(threw);
}

TEST(empty_and_vertex_only_trees) {
  ST empty;
  CHECK(tdageom::persistence_diagram(filtered_complex_of(empty), 2).empty());
  std::vector<Listed> vertices{{{3}, 0.5}, {{1}, 0.25}, {{7}, 0.25}};
  ST a = tree_of(vertices);
  ST b = tree_of(vertices);
  std::string why;
  CHECK(same_pairs(tdageom::persistence_diagram(filtered_complex_of(b), 2), gudhi_pairs(a, 2), why));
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
  const auto cx = filtered_complex_of(flag);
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
  CHECK(!tdageom::detail_twist::top_outnumbers_below(filtered_complex_of(s)));
}
