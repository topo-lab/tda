// Bit-identity of the bulk weighted-alpha builder (alpha_complex.hpp, the oracle of the Rust port (src/geom until 2026-10-15))
// against the builder it replaced, frozen in alpha_reference.hpp.
//
// The failure list these tests answer is written out in full at the top of
// test/alpha_oracle.test.mjs (F1-F29); the items checked here are named per
// test. The end-to-end oracle there pins the public API to a recording of the
// old engine; this file pins the C++ builder itself, on more inputs and with
// one thing the recording cannot do: hand both builders the SAME
// triangulation, which is the only way to compare them on exact duplicate
// points (Geogram triangulates those differently from call to call).
#include "tdd.hpp"

#include "alpha_complex.hpp"
#include "alpha_reference.hpp"
#include "sphere_fixture.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <array>
#include <map>
#include <random>
#include <string>
#include <vector>

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

// How Geogram treated an input from call to call, until the Rust
// triangulations replaced it (2026-10-15; they are functions of their input,
// so every input below reproduces now, and the categories only decide which
// inputs are compared on one shared triangulation). Its insertion order was
// randomized (std::random_device), and on some degenerate input the
// triangulation followed it:
//   kVaries     - a cocircular grid on the 2D path (BPOW2d): measured
//                 natively, 6 distinct triangulations in 30 calls for 9x9 and
//                 27 for 12x12 (the 3D lattices below gave 1 in 30);
//   kDuplicates - exact duplicate points: the surviving copy and the
//                 triangulation change, and Geogram's inexact walk can run
//                 away (measured natively: 2 of 24 triangulations of 200
//                 points plus 40 copies did not finish in 60 s, because
//                 Delaunay3d::locate_inexact decrements its step budget past
//                 zero). These are never handed to Geogram here; see
//                 duplicate_cells().
// Neither can be compared across two builder calls, only on one shared
// triangulation, which is what the first test below does for every input.
enum class Geogram { kReproducible, kVaries, kDuplicates };

struct Input {
  std::string name;
  std::vector<double> coords;  // x, y, z, w per point
  Geogram geogram = Geogram::kReproducible;
  bool reproducible() const { return geogram == Geogram::kReproducible; }
};

std::vector<double> cube(int n, std::uint64_t seed, double wmax = 0, double scale = 1,
                         double offset = 0) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0, 1);
  std::vector<double> c;
  for (int i = 0; i < n; ++i) {
    const double x = offset + scale * u(rng), y = offset + scale * u(rng),
                 z = offset + scale * u(rng);
    c.insert(c.end(), {x, y, z, wmax * u(rng)});
  }
  return c;
}

std::vector<double> lattice(int k, int kind) {  // 0 cubic, 1 fcc, 2 bcc, 3 weighted cubic
  std::vector<double> c;
  for (int x = 0; x < k; ++x)
    for (int y = 0; y < k; ++y)
      for (int z = 0; z < k; ++z) {
        if (kind == 1 && (x + y + z) % 2 != 0) continue;
        const double w = kind == 3 ? ((x + y + z) % 2 == 0 ? 0.0 : 0.1) : 0.0;
        c.insert(c.end(), {double(x), double(y), double(z), w});
      }
  if (kind == 2) {
    for (int x = 0; x + 1 < k; ++x)
      for (int y = 0; y + 1 < k; ++y)
        for (int z = 0; z + 1 < k; ++z) c.insert(c.end(), {x + 0.5, y + 0.5, z + 0.5, 0.0});
  }
  return c;
}

std::vector<Input> inputs() {
  std::vector<Input> in;
  // F7, F10: every rank, the smallest sizes.
  in.push_back({"one_point", {0.5, -1, 2, 0}});
  in.push_back({"coincident_weighted", {1, 1, 1, 0.1, 1, 1, 1, 0.3, 1, 1, 1, 0.2}});
  in.push_back({"coincident_tied", {2, 2, 2, 0.2, 2, 2, 2, 0.2, 2, 2, 2, 0.1}});
  in.push_back({"two_points", {0, 0, 0, 0, 1, 0, 0, 0}});
  in.push_back({"collinear_middle_hidden", {0, 0, 0, 3, 1, 0, 0, 0, 2, 0, 0, 3}});
  in.push_back({"triangle", {0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0}});
  in.push_back({"square_cocircular", {0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0}});
  in.push_back({"tetra", {0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0}});
  in.push_back({"six_points_one_hidden",
                {0, 0, 0, 0, 4, 0, 0, 0, 0, 4, 0, 0, 0, 0, 4, 0, 1, 1, 1, 2, 1.1, 1, 1, 0}});
  {  // F7: collinear, tilted, weighted
    std::mt19937_64 rng(8);
    std::uniform_real_distribution<double> u(0, 1);
    std::vector<double> c;
    for (int i = 0; i < 30; ++i) {
      const double t = 3 * u(rng) - 1;
      c.insert(c.end(), {t, 2 * t, -t, 0.05 * u(rng)});
    }
    in.push_back({"collinear_weighted_30", c});
  }
  {  // F7: coplanar, tilted, weighted; and a coplanar grid (ties)
    std::mt19937_64 rng(20);
    std::uniform_real_distribution<double> u(0, 1);
    std::vector<double> c;
    for (int i = 0; i < 200; ++i) {
      const double s = 4 * u(rng) - 2, t = 4 * u(rng) - 2;
      c.insert(c.end(), {s, t, s + 0.5 * t, 0.05 * u(rng)});
    }
    in.push_back({"coplanar_weighted_200", c});
    std::vector<double> g;
    for (int x = 0; x < 9; ++x)
      for (int y = 0; y < 9; ++y) g.insert(g.end(), {double(x), double(y), 0, 0});
    in.push_back({"coplanar_grid_9x9", g, Geogram::kVaries});
  }
  // F1-F5, F8: general position, weighted, hidden-heavy.
  in.push_back({"uniform_500", cube(500, 1)});
  in.push_back({"uniform_weighted_500", cube(500, 2, 0.002)});
  in.push_back({"uniform_hidden_heavy_500", cube(500, 3, 0.05)});
  in.push_back({"sphere_fixture", sphere_3d_alpha_coords()});
  {  // F4: two far clusters, a thin slab (sliver tail), an offset cloud
    auto a = cube(150, 4), b = cube(150, 5, 0, 1, 1000);
    a.insert(a.end(), b.begin(), b.end());
    in.push_back({"two_clusters", a});
    auto slab = cube(300, 6);
    for (std::size_t i = 0; i < slab.size(); i += 4) slab[i + 2] *= 1e-7;
    in.push_back({"thin_slab", slab});
    in.push_back({"offset_1e5", cube(300, 7, 0.001, 1, 1e5)});
  }
  // F12, F13: cospherical lattices.
  in.push_back({"cubic_6", lattice(6, 0)});
  in.push_back({"fcc_7", lattice(7, 1)});
  in.push_back({"bcc_5", lattice(5, 2)});
  in.push_back({"cubic_weighted_6", lattice(6, 3)});
  // F16: finite input whose filtration has Infinity and NaN values.
  in.push_back({"huge_weights_inf", cube(30, 30, 1e200)});
  in.push_back({"huge_weights_nan", cube(30, 31, 1e200, 1e-100)});
  {  // F11: exact duplicates (and a duplicated lattice).
    auto c = cube(200, 9);
    for (int i = 0; i < 40; ++i)
      c.insert(c.end(), {c[20 * i], c[20 * i + 1], c[20 * i + 2], c[20 * i + 3]});
    in.push_back({"uniform_with_duplicates", c, Geogram::kDuplicates});
    auto g = lattice(4, 0);
    const auto copy = g;
    g.insert(g.end(), copy.begin(), copy.begin() + 40);
    in.push_back({"cubic_with_duplicates", g, Geogram::kDuplicates});
  }
  // F14: size, and vertex ids past 2^16 (rank 2 keeps it cheap under ASan).
  in.push_back({"uniform_20000", cube(20000, 10)});
  {
    std::mt19937_64 rng(66);
    std::uniform_real_distribution<double> u(0, 1);
    std::vector<double> c;
    for (int i = 0; i < 70000; ++i) {
      const double s = u(rng), t = u(rng);
      c.insert(c.end(), {s, t, 0.25 * s - 0.5 * t, 0.0});
    }
    in.push_back({"coplanar_70000", c});
  }
  return in;
}

// A triangulation of input with exact duplicates, without asking Geogram to
// triangulate duplicates: the distinct points are triangulated, and each
// group of coincident points is represented in the cells by one copy (the
// first copy for even groups, the last for odd ones, so both id orders occur)
// while the other copies are hidden, which is the shape Geogram's own output
// takes. Both builders are then handed this one triangulation.
tdageom::detail_alpha::AlphaCells duplicate_cells(const std::vector<double>& coords) {
  const std::size_t n = coords.size() / 4;
  std::map<std::array<double, 4>, std::vector<int>> groups;
  std::vector<std::array<double, 4>> order;
  for (std::size_t i = 0; i < n; ++i) {
    const std::array<double, 4> key{coords[4 * i], coords[4 * i + 1], coords[4 * i + 2], coords[4 * i + 3]};
    auto& g = groups[key];
    if (g.empty()) order.push_back(key);
    g.push_back(int(i));
  }
  std::vector<double> distinct;
  std::vector<int> survivor;
  for (std::size_t k = 0; k < order.size(); ++k) {
    const auto& g = groups[order[k]];
    distinct.insert(distinct.end(), order[k].begin(), order[k].end());
    survivor.push_back(k % 2 == 0 ? g.front() : g.back());
  }
  const auto base = tdageom::detail_alpha::alpha_cells(distinct);
  tdageom::detail_alpha::AlphaCells out;
  out.rank = base.rank;
  out.best = survivor[std::size_t(base.best)];
  out.is_hidden.assign(n, 1);
  for (std::size_t k = 0; k < survivor.size(); ++k) {
    if (base.rank == 0 || !base.is_hidden[k]) out.is_hidden[std::size_t(survivor[k])] = 0;
  }
  for (const int v : base.cells) out.cells.push_back(survivor[std::size_t(v)]);
  return out;
}

tdageom::detail_alpha::AlphaCells cells_for(const Input& in) {
  return in.geogram == Geogram::kDuplicates ? duplicate_cells(in.coords)
                                            : tdageom::detail_alpha::alpha_cells(in.coords);
}

tdageom::AlphaFiltration filtration_for(const Input& in) {
  return tdageom::detail_alpha::filtration_from_cells(in.coords, cells_for(in));
}

alpha_reference::Cells to_reference(const tdageom::detail_alpha::AlphaCells& c) {
  alpha_reference::Cells r;
  r.rank = c.rank;
  r.best = c.best;
  r.is_hidden = c.is_hidden;
  const std::size_t m = std::size_t(c.rank) + 1;
  if (c.rank > 0) {
    for (std::size_t i = 0; i < c.cells.size(); i += m) {
      r.cells.emplace_back(c.cells.begin() + std::ptrdiff_t(i),
                           c.cells.begin() + std::ptrdiff_t(i + m));
    }
  }
  return r;
}

// Same simplices, same order, same value bits (NaN compared by bits too).
bool same_stream(const std::vector<tdageom::AlphaSimplex>& a,
                 const std::vector<alpha_reference::AlphaSimplex>& b, std::string& why) {
  if (a.size() != b.size()) {
    why = "sizes " + std::to_string(a.size()) + " vs " + std::to_string(b.size());
    return false;
  }
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (a[i].vertices != b[i].vertices) {
      why = "vertices differ at " + std::to_string(i);
      return false;
    }
    if (std::memcmp(&a[i].filtration, &b[i].filtration, sizeof(double)) != 0) {
      why = "value bits differ at " + std::to_string(i);
      return false;
    }
  }
  return true;
}

std::vector<double> cutoffs_for(const std::vector<alpha_reference::AlphaSimplex>& full) {
  std::vector<double> values;
  for (const auto& s : full)
    if (!std::isnan(s.filtration)) values.push_back(s.filtration);
  std::sort(values.begin(), values.end());
  std::vector<double> cut = {kInf};
  if (!values.empty()) {
    cut.push_back(values[values.size() / 2]);       // a value that occurs: kept (F6)
    cut.push_back(values[values.size() / 10]);      // low: many components
  }
  cut.push_back(1e-300);                            // below every edge (F6, F26)
  return cut;
}

}  // namespace

// F1-F8, F11-F14, F16: the bulk bookkeeping against the frozen one, both fed
// one triangulation, at four cutoffs each.
TEST(bulk_bookkeeping_matches_reference_on_a_shared_triangulation) {
  for (const auto& in : inputs()) {
    const auto cells = cells_for(in);
    const auto ref_cells = to_reference(cells);
    const auto full = ref_cells.rank == 0
                          ? alpha_reference::weighted_alpha_complex_3d(in.coords)
                          : alpha_reference::bookkeeping(in.coords, ref_cells, kInf);
    const auto filtration = tdageom::detail_alpha::filtration_from_cells(in.coords, cells);
    for (const double cut : cutoffs_for(full)) {
      std::vector<alpha_reference::AlphaSimplex> want;
      if (ref_cells.rank == 0) {
        want = alpha_reference::weighted_alpha_complex_3d(in.coords, cut);
      } else {
        want = alpha_reference::bookkeeping(in.coords, ref_cells, cut);
      }
      const auto got = tdageom::alpha_simplices(filtration, cut);
      std::string why;
      const bool same = same_stream(got, want, why);
      if (!same) std::printf("  %s (cut %.17g): %s\n", in.name.c_str(), cut, why.c_str());
      CHECK(same);
    }
  }
}

// F1, F7, F17: the triangulation stage is the old one, verbatim. Geogram
// returns cells in an order that depends on its randomized insertion, so the
// cells are compared as sorted sets, and only on input whose triangulation
// does not itself vary between calls (see Geogram above).
TEST(triangulation_stage_matches_reference) {
  for (const auto& in : inputs()) {
    if (!in.reproducible()) continue;
    const auto got = to_reference(tdageom::detail_alpha::alpha_cells(in.coords));
    auto want = alpha_reference::triangulate(in.coords);
    auto norm = [](std::vector<std::vector<int>> cells) {
      for (auto& c : cells) std::sort(c.begin(), c.end());
      std::sort(cells.begin(), cells.end());
      return cells;
    };
    const bool same = got.rank == want.rank && got.best == want.best &&
                      got.is_hidden == want.is_hidden && norm(got.cells) == norm(want.cells);
    if (!same) std::printf("  %s: triangulation differs\n", in.name.c_str());
    CHECK(same);
  }
}

// F18 (C++ side): the public C++ entry point, end to end, on every input the
// old builder reproduces.
TEST(entry_point_matches_reference_end_to_end) {
  for (const auto& in : inputs()) {
    if (!in.reproducible()) continue;
    for (const double cut : {kInf, 0.01}) {
      std::string why;
      const bool same = same_stream(tdageom::weighted_alpha_complex_3d(in.coords, cut),
                                    alpha_reference::weighted_alpha_complex_3d(in.coords, cut),
                                    why);
      if (!same) std::printf("  %s (cut %g): %s\n", in.name.c_str(), cut, why.c_str());
      CHECK(same);
    }
  }
}

// F17, F9: the old builder's errors, same type and same message. (The
// fourth case, until 2026-10-15, was 30 points scaled by 1e150, on which
// Geogram's predicates overflowed and returned no tetrahedra. The Rust
// triangulation scales the sites by a power of two first and triangulates
// them, so full-rank input no longer reaches the "no tetrahedra" error; see
// extreme_scale_is_triangulated below.)
TEST(entry_point_errors_match_reference) {
  const std::vector<std::vector<double>> bad = {
      {},                              // empty
      {0, 0, 0},                       // not a multiple of 4
      {0, 0, 0, 0, 1, 0, 0, -1},       // negative weight
  };
  for (const auto& coords : bad) {
    std::string got, want;
    try {
      tdageom::weighted_alpha_complex_3d(coords);
    } catch (const std::exception& e) {
      got = e.what();
    }
    try {
      alpha_reference::weighted_alpha_complex_3d(coords);
    } catch (const std::exception& e) {
      want = e.what();
    }
    if (got != want) std::printf("  got \"%s\", want \"%s\"\n", got.c_str(), want.c_str());
    CHECK(!want.empty());
    CHECK(got == want);
  }
}

// The input that made Geogram's predicates overflow (coordinates near 1e150)
// is triangulated like the same cloud at unit scale: the same number of
// tetrahedra, and no error.
TEST(extreme_scale_is_triangulated) {
  const auto unit = tdageom::regular_triangulation_3d(cube(30, 3, 0, 1));
  for (const double scale : {1e-150, 1e-80, 1e80, 1e150}) {
    const auto rt = tdageom::regular_triangulation_3d(cube(30, 3, 0, scale));
    if (rt.tets.size() != unit.tets.size()) std::printf("  scale %g: %zu tetrahedra, want %zu\n", scale, rt.tets.size(), unit.tets.size());
    CHECK(rt.tets.size() == unit.tets.size());
  }
}

// F1, F3: every facet entry names the facet that omits that vertex; every
// face of every simplex is present exactly once; vertices are ascending and
// each dimension is in strict lexicographic order.
TEST(facet_tables_and_lexicographic_order) {
  for (const auto& in : inputs()) {
    const auto f = filtration_for(in);
    bool ok = true;
    for (int d = 0; d <= f.dimension && ok; ++d) {
      const std::size_t m = std::size_t(d) + 1, n = f.count(d);
      ok = ok && f.simplices[d].size() == n * m;
      for (std::size_t i = 0; i < n && ok; ++i) {
        const int* s = &f.simplices[d][i * m];
        for (std::size_t j = 1; j < m; ++j) ok = ok && s[j - 1] < s[j];
        if (i > 0) ok = ok && std::lexicographical_compare(s - m, s, s, s + m);
        if (d == 0) continue;
        for (std::size_t skip = 0; skip < m; ++skip) {
          const std::uint32_t k = f.facets[d][i * m + skip];
          ok = ok && k < f.count(d - 1);
          if (!ok) break;
          const int* t = &f.simplices[d - 1][std::size_t(k) * (m - 1)];
          std::size_t at = 0;
          for (std::size_t j = 0; j < m; ++j)
            if (j != skip) ok = ok && t[at++] == s[j];
        }
      }
    }
    if (!ok) std::printf("  %s: malformed filtration\n", in.name.c_str());
    CHECK(ok);
  }
}

// F28: every face's value is <= every coface's, exactly, so the fused and
// handle paths' lowering of faces above cofaces is the identity on alpha and
// the reducer sees the filtration the old fused path reduced. (NaN inputs
// compare false either way and are refused before ordering; see F16.)
TEST(values_are_exactly_monotone) {
  for (const auto& in : inputs()) {
    if (in.name == "huge_weights_nan") continue;
    const auto f = filtration_for(in);
    std::size_t violations = 0;
    for (int d = 1; d <= f.dimension; ++d) {
      const std::size_t m = std::size_t(d) + 1;
      for (std::size_t i = 0; i < f.count(d); ++i)
        for (std::size_t skip = 0; skip < m; ++skip)
          if (f.values[d - 1][f.facets[d][i * m + skip]] > f.values[d][i]) ++violations;
    }
    if (violations) std::printf("  %s: %zu faces above a coface\n", in.name.c_str(), violations);
    CHECK(violations == 0);
  }
}

// F13, F16: the documented order (value, then dimension, then lexicographic
// on the increasing vertex lists), against that comparator run through
// std::stable_sort. test_alpha_persistence.cpp checks the same order against
// a real Gudhi::Simplex_tree's simplices.
TEST(filtration_order_is_the_documented_order) {
  for (const auto& in : inputs()) {
    if (in.name == "huge_weights_nan") continue;
    const auto f = filtration_for(in);
    for (const double cut : {kInf, 0.05}) {
      struct S {
        std::vector<int> asc;
        double value;
      };
      std::vector<S> all;
      for (int d = 0; d <= f.dimension; ++d) {
        const std::size_t m = std::size_t(d) + 1;
        for (std::size_t i = 0; i < f.count(d); ++i) {
          if (f.values[d][i] > cut) continue;
          S s{{}, f.values[d][i]};
          for (std::size_t j = 0; j < m; ++j) s.asc.push_back(f.simplices[d][i * m + j]);
          all.push_back(std::move(s));
        }
      }
      std::stable_sort(all.begin(), all.end(), [](const S& a, const S& b) {
        if (a.value != b.value) return a.value < b.value;
        if (a.asc.size() != b.asc.size()) return a.asc.size() < b.asc.size();
        return std::lexicographical_compare(a.asc.begin(), a.asc.end(), b.asc.begin(),
                                            b.asc.end());
      });
      const auto order = tdageom::filtration_order(f, cut);
      bool same = order.order.size() == all.size();
      for (std::size_t r = 0; same && r < all.size(); ++r) {
        int d = 0;
        std::size_t i = 0;
        order.locate(order.order[r], d, i);
        const std::size_t m = std::size_t(d) + 1;
        std::vector<int> asc;
        for (std::size_t j = 0; j < m; ++j) asc.push_back(f.simplices[d][i * m + j]);
        same = asc == all[r].asc &&
               std::memcmp(&f.values[d][i], &all[r].value, sizeof(double)) == 0 &&
               order.rank[order.order[r]] == r;
      }
      if (!same) std::printf("  %s (cut %g): order differs\n", in.name.c_str(), cut);
      CHECK(same);
    }
  }
}

// F16: a NaN value has no place in that order (the comparator is then not a
// strict weak order and std::stable_sort is undefined), so ordering refuses,
// naming the problem. The lexicographic C++ entry point keeps returning the
// NaN values exactly as the old builder did (checked above).
TEST(nan_values_are_refused_by_the_ordering) {
  const auto f = tdageom::weighted_alpha_filtration_3d(cube(30, 31, 1e200, 1e-100));
  bool has_nan = false;
  for (int d = 0; d <= f.dimension; ++d)
    for (const double v : f.values[d]) has_nan = has_nan || std::isnan(v);
  CHECK(has_nan);
  std::string message;
  try {
    tdageom::filtration_order(f, kInf);
  } catch (const std::domain_error& e) {
    message = e.what();
  }
  CHECK(message.find("NaN") != std::string::npos);
}
