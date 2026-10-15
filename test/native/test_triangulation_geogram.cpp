// The 3D regular triangulation (src/geom/regular_triangulation.hpp, now the
// Rust triangulation of rust/tda-core/src/triangulation) against the Geogram
// path it replaced (geogram_oracle.hpp, the old wrapper verbatim), through
// each of the three entry points:
//
//   alpha  regular_triangulation_3d            input order is the priority
//   kfold  regular_triangulation_3d_real_weights   Morton rank is the priority
//   dcech  delaunay_triangulation_3d           Morton, repeated sites merged
//
// Compared: the set of finite tetrahedra (as vertex sets), the hidden flags,
// and on the alpha path the weighted alpha filtration built on each
// triangulation (detail_alpha::filtration_from_cells: every simplex and every
// value bit). Equality is required wherever Geogram's output is a function of
// its input, i.e. everywhere except repeated positions on the paths where
// Geogram did not merge them (it kept a copy chosen by its insertion order
// there, whatever the weights; see repeated_positions_keep_the_heaviest_copy).
//
// The full-scale differential (180,000 inputs) is
// benchmarks/triangulation/fuzz_geogram.cpp; this file runs the same families
// at a size that suits the sanitizer build.
#include "tdd.hpp"

#include "../../src/geom/alpha_complex.hpp"
#include "../../src/geom/regular_triangulation.hpp"
#include "geogram_oracle.hpp"
#include "triangulation_families.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <set>
#include <string>
#include <vector>

namespace {

using tri_families::Rng;
using Tets = std::vector<std::array<int, 4>>;

struct Tri {
  Tets tets;
  std::vector<char> hidden;
};

// `real_input`: real weights with the input index as priority (the alpha
// path's order without its weight guard), for the k-fold sites' negative
// weights in the fuzz.
enum class Path { alpha, kfold, dcech, real_input };
const char* path_name(Path p) {
  return p == Path::alpha ? "alpha" : p == Path::kfold ? "kfold" : p == Path::dcech ? "dcech" : "real";
}

Tri rust_rt(const std::vector<double>& c, Path p) {
  const auto r = p == Path::alpha   ? tdageom::regular_triangulation_3d(c)
                 : p == Path::kfold ? tdageom::regular_triangulation_3d_real_weights(c)
                 : p == Path::dcech ? tdageom::delaunay_triangulation_3d(c)
                                    : tdageom::regular_triangulation_3d_real_weights(c, false);
  return {r.tets, r.is_hidden};
}

Tri geogram_rt(const std::vector<double>& c, Path p) {
  const auto r = p == Path::alpha   ? geogram_oracle::regular_triangulation_3d(c)
                 : p == Path::kfold ? geogram_oracle::regular_triangulation_3d_real_weights(c)
                 : p == Path::dcech ? geogram_oracle::delaunay_triangulation_3d(c)
                                    : geogram_oracle::regular_triangulation_3d_real_weights(c, false);
  return {r.tets, r.is_hidden};
}

std::set<std::array<int, 4>> canon(const Tets& tets) {
  std::set<std::array<int, 4>> s;
  for (auto t : tets) {
    std::sort(t.begin(), t.end());
    s.insert(t);
  }
  return s;
}

bool same_filtration(const tdageom::AlphaFiltration& a, const tdageom::AlphaFiltration& b) {
  if (a.dimension != b.dimension) return false;
  for (int d = 0; d <= a.dimension; ++d) {
    if (a.simplices[d] != b.simplices[d]) return false;
    if (a.values[d].size() != b.values[d].size()) return false;
    if (!a.values[d].empty() &&
        std::memcmp(a.values[d].data(), b.values[d].data(), a.values[d].size() * sizeof(double)) != 0)
      return false;
  }
  return true;
}

tdageom::AlphaFiltration alpha_of(const std::vector<double>& coords, const Tri& t) {
  tdageom::detail_alpha::AlphaCells c;
  c.rank = 3;
  c.is_hidden = t.hidden;
  for (const auto& tet : t.tets) c.cells.insert(c.cells.end(), tet.begin(), tet.end());
  return tdageom::detail_alpha::filtration_from_cells(coords, c);
}

int g_compared = 0, g_agreed = 0;
std::size_t g_tets = 0;

// Compares both triangulators on `coords` along `path`; with `alpha` also the
// weighted alpha filtration bits. Prints one line when `print`.
bool agree(const std::string& name, const std::vector<double>& coords, Path path, bool alpha = false,
           bool print = true) {
  const Tri g = geogram_rt(coords, path), r = rust_rt(coords, path);
  const auto sg = canon(g.tets), sr = canon(r.tets);
  const bool same_tets = sg == sr && g.tets.size() == sg.size() && r.tets.size() == sr.size();
  const bool same_hidden = g.hidden == r.hidden;
  bool same_alpha = true;
  if (alpha && !g.tets.empty()) same_alpha = same_filtration(alpha_of(coords, g), alpha_of(coords, r));
  const bool ok = same_tets && same_hidden && same_alpha;
  ++g_compared;
  g_agreed += ok;
  g_tets += g.tets.size();
  if (print || !ok) {
    std::printf("  %-36s %-5s n=%-6zu tets %-6zu %s%s\n", name.c_str(), path_name(path), coords.size() / 4,
                g.tets.size(), ok ? "agree" : "DISAGREE",
                alpha ? (same_alpha ? ", alpha bits equal" : ", alpha bits DIFFER") : "");
  }
  return ok;
}

}  // namespace

TEST(random_clouds_all_paths) {
  for (std::size_t n : {5, 10, 300, 2000, 10000}) {
    Rng rng(1000 + n);
    const auto c = tri_families::uniform(rng, int(n), 0.0);
    CHECK(agree("uniform " + std::to_string(n), c, Path::alpha, n <= 2000));
    CHECK(agree("uniform " + std::to_string(n), c, Path::kfold));
    CHECK(agree("uniform " + std::to_string(n), c, Path::dcech));
  }
}

TEST(weighted_clouds_with_hidden_sites) {
  for (double wmax : {0.002, 0.05, 0.3}) {
    Rng rng(77);
    const auto c = tri_families::uniform(rng, 400, wmax);
    CHECK(agree("weighted wmax=" + std::to_string(wmax), c, Path::alpha, true));
    CHECK(agree("weighted wmax=" + std::to_string(wmax), c, Path::kfold));
  }
  for (double w : {0.1, 0.6, 1.2}) {
    const auto c = tri_families::grid(5, w);
    CHECK(agree("grid 5^3 odd weight " + std::to_string(w), c, Path::alpha, true));
    CHECK(agree("grid 5^3 odd weight " + std::to_string(w), c, Path::kfold));
  }
  // Order-2 sites of the k-fold level sweep (centroids of pairs, weights
  // |loc|^2 - mean |a|^2 <= 0), on the k-fold path.
  for (int m : {12, 30}) {
    Rng rng(4242 + std::uint64_t(m));
    CHECK(agree("order-2 sites of " + std::to_string(m) + " points", tri_families::order2_sites(rng, m),
                Path::kfold));
  }
}

TEST(cospherical_lattices) {
  for (int k : {2, 3, 4, 5, 6, 8}) {
    const auto c = tri_families::grid(k, 0.0);
    CHECK(agree("integer grid " + std::to_string(k) + "^3", c, Path::alpha, k <= 6));
    CHECK(agree("integer grid " + std::to_string(k) + "^3", c, Path::kfold));
    CHECK(agree("integer grid " + std::to_string(k) + "^3", c, Path::dcech));
  }
  CHECK(agree("fcc 6", tri_families::fcc(6), Path::alpha, true));
  CHECK(agree("fcc 6", tri_families::fcc(6), Path::dcech));
  CHECK(agree("bcc 4", tri_families::bcc(4), Path::alpha, true));
  CHECK(agree("bcc 4", tri_families::bcc(4), Path::dcech));
  CHECK(agree("fibonacci sphere 200", tri_families::fibonacci_sphere(200), Path::alpha, true));
  CHECK(agree("fibonacci sphere 200", tri_families::fibonacci_sphere(200), Path::dcech));
}

TEST(slivers_flat_and_small_inputs) {
  {
    Rng rng(2003);
    auto c = tri_families::uniform(rng, 500, 0.0);
    for (std::size_t i = 2; i < c.size(); i += 4) c[i] *= 1e-7;
    CHECK(agree("thin slab 1e-7", c, Path::alpha, true));
    CHECK(agree("thin slab 1e-7", c, Path::dcech));
  }
  {
    std::vector<double> c;
    for (int x = 0; x < 6; ++x)
      for (int y = 0; y < 6; ++y) c.insert(c.end(), {double(x), double(y), 0.0, 0.0});
    c.insert(c.end(), {2.5, 2.5, 1.0, 0.0});
    CHECK(agree("6x6 plane + apex", c, Path::alpha, true));
    CHECK(agree("6x6 plane + apex", c, Path::dcech));
  }
  {
    auto c = tri_families::grid(6, 0.0);
    Rng rng(8);
    for (std::size_t i = 0; i < c.size(); i += 4)
      for (int d = 0; d < 3; ++d) c[i + std::size_t(d)] += (rng.next() - 0.5) * 1e-12;
    CHECK(agree("grid 6^3 jittered 1e-12", c, Path::alpha, true));
    CHECK(agree("grid 6^3 jittered 1e-12", c, Path::dcech));
  }
  {
    Rng rng(2004);
    auto c = tri_families::uniform(rng, 300, 0.001);
    for (std::size_t i = 0; i < c.size(); i += 4)
      for (int d = 0; d < 3; ++d) c[i + std::size_t(d)] += 1e5;
    CHECK(agree("offset 1e5", c, Path::alpha, true));
  }
  for (int n = 0; n <= 5; ++n) {
    Rng rng(50 + std::uint64_t(n));
    const auto c = tri_families::uniform(rng, n, 0.0);
    for (Path p : {Path::alpha, Path::kfold, Path::dcech}) CHECK(agree("random " + std::to_string(n), c, p));
  }
  const std::vector<double> coplanar = {0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 0.5, 0.5, 0, 0};
  const std::vector<double> cube = {0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0};
  for (Path p : {Path::alpha, Path::kfold, Path::dcech}) {
    CHECK(agree("5 coplanar points", coplanar, p));
    CHECK(agree("5 cube corners", cube, p));
  }
}

TEST(repeated_sites_merged_path) {
  {
    Rng rng(31);
    auto c = tri_families::uniform(rng, 200, 0.0);
    const auto base = c;
    for (int i = 0; i < 40; ++i)
      for (int d = 0; d < 4; ++d) c.push_back(base[std::size_t(4 * (5 * i) + d)]);
    CHECK(agree("200 + 40 copies", c, Path::dcech));
  }
  {
    auto g = tri_families::grid(4, 0.0);
    const auto gb = g;
    for (int i = 0; i < 64; i += 3)
      for (int d = 0; d < 4; ++d) g.push_back(gb[std::size_t(4 * i + d)]);
    CHECK(agree("grid 4^3 + copies", g, Path::dcech));
  }
}

TEST(repeated_positions_keep_the_heaviest_copy) {
  // Unmerged in Geogram (the alpha and k-fold paths): Geogram kept the copy
  // its insertion order met first, whatever the weights (research report 01,
  // §1.3.1: on inputs like these, 100 of 100 Geogram runs had at least one
  // lighter copy as a vertex). The
  // Rust triangulation keeps the heaviest copy of each position, the smallest
  // index on a tie, so the output equals the triangulation of the input
  // without the dominated copies (Geogram's, here: that input has no
  // repeats), and the dominated copies are hidden.
  int checked = 0;
  for (int seed = 0; seed < 20; ++seed) {
    Rng rng(900 + std::uint64_t(seed));
    auto c = tri_families::uniform(rng, 30, 0.0);
    for (int i = 0; i < 30; i += 3) c.insert(c.end(), {c[std::size_t(4 * i)], c[std::size_t(4 * i + 1)], c[std::size_t(4 * i + 2)], 0.01});
    // the dominated copies are the originals 0, 3, ..., 27
    std::vector<double> kept;
    std::vector<int> ids;
    for (int i = 0; i < 40; ++i) {
      if (i < 30 && i % 3 == 0) continue;
      kept.insert(kept.end(), c.begin() + 4 * i, c.begin() + 4 * i + 4);
      ids.push_back(i);
    }
    for (Path p : {Path::alpha, Path::kfold}) {
      const Tri got = rust_rt(c, p);
      Tri want = geogram_rt(kept, p);
      for (auto& t : want.tets)
        for (auto& v : t) v = ids[std::size_t(v)];
      CHECK(canon(got.tets) == canon(want.tets));
      for (int i = 0; i < 30; i += 3) CHECK(got.hidden[std::size_t(i)] == 1);
      for (int i = 30; i < 40; ++i) CHECK(got.hidden[std::size_t(i)] == 0);
      ++checked;
    }
  }
  std::printf("  %d triangulations with ten heavier copies each: the heavier copies are the vertices\n", checked);
  // Equal weights: the smallest index, on every path.
  Rng rng(72);
  auto c = tri_families::uniform(rng, 60, 0.0);
  const auto base = c;
  for (int i = 0; i < 60; i += 5)
    for (int d = 0; d < 4; ++d) c.push_back(base[std::size_t(4 * i + d)]);
  for (Path p : {Path::alpha, Path::kfold, Path::dcech}) {
    const Tri all = rust_rt(c, p), first = rust_rt(base, p);
    CHECK(canon(all.tets) == canon(first.tets));
    for (std::size_t i = 60; i < all.hidden.size(); ++i) CHECK(all.hidden[i] == 1);
  }
}

TEST(lattice_and_uniform_fuzz) {
  // The families of the full-scale fuzz (benchmarks/triangulation), 1/20 of
  // its size: exact ties everywhere (cospherical, coplanar, collinear hull
  // sites), hidden sites, near-degenerate jitter, k-fold level-2 sites.
  const int before = g_compared - g_agreed;
  const int cases = tri_families::run_families(100, [](const std::vector<double>& c, bool det, bool merge) {
    bool negative = false;
    for (std::size_t i = 3; i < c.size(); i += 4) negative = negative || c[i] < 0;
    const Path p = det ? (merge ? Path::dcech : Path::kfold) : (negative ? Path::real_input : Path::alpha);
    return agree("", c, p, false, false);
  });
  std::printf("  %d fuzz inputs, %d disagree\n", cases, g_compared - g_agreed - before);
  CHECK(g_compared - g_agreed == before);
}

// ---- 2D ------------------------------------------------------------------

using Tris = std::vector<std::array<int, 3>>;

std::set<std::array<int, 3>> canon3(const Tris& tris) {
  std::set<std::array<int, 3>> s;
  for (auto t : tris) {
    std::sort(t.begin(), t.end());
    s.insert(t);
  }
  return s;
}

std::vector<double> planar(Rng& rng, int n, double wmax) {
  std::vector<double> c;
  for (int i = 0; i < n; ++i) {
    const double u = rng.next(), v = rng.next(), w = wmax * rng.next();
    c.insert(c.end(), {u, v, w});
  }
  return c;
}

std::vector<double> planar_grid(int k, double step = 1.0) {
  std::vector<double> c;
  for (int x = 0; x < k; ++x)
    for (int y = 0; y < k; ++y) c.insert(c.end(), {step * x, step * y, 0.0});
  return c;
}

TEST(planar_general_position_agrees_with_geogram) {
  // Where the 2D triangulation is unique (no four cocircular lifted sites),
  // the consistent tie rule never decides and the output is Geogram's, on
  // both paths: the alpha path (input index as priority; Geogram's random
  // order) and the Delaunay–Čech path (Morton rank, merged repeats).
  int compared = 0, agreed = 0;
  std::size_t tris = 0;
  for (int k = 0; k < 400; ++k) {
    Rng rng(5000 + std::uint64_t(k));
    const int n = 3 + k % 300;
    const auto c = planar(rng, n, k % 2 ? 0.01 : 0.0);
    for (const bool det : {false, true}) {
      const auto r = tdageom::regular_triangulation_2d(c, det);
      const auto g = geogram_oracle::regular_triangulation_2d(c, det, det);
      ++compared;
      agreed += canon3(r.tris) == canon3(g.tris) && r.is_hidden == g.is_hidden;
      tris += g.tris.size();
    }
  }
  std::printf("  %d of %d planar general-position triangulations agree, %zu Geogram triangles\n", agreed, compared, tris);
  CHECK(agreed == compared);
}

TEST(planar_cocircular_input_is_a_function_of_the_input) {
  // Integer grids: four cocircular sites in every unit square. Geogram's 2D
  // tie rule is not a consistent perturbation, so its output followed its
  // randomized insertion order (alpha path); the Rust rule gives one
  // triangulation, whatever the call.
  for (int k : {4, 9, 12}) {
    const auto c = planar_grid(k);
    std::set<std::set<std::array<int, 3>>> geogram, rust;
    for (int call = 0; call < 30; ++call) {
      geogram.insert(canon3(geogram_oracle::regular_triangulation_2d(c, false, false).tris));
      rust.insert(canon3(tdageom::regular_triangulation_2d(c, false).tris));
    }
    std::printf("  %dx%d grid, 30 calls: Geogram %zu distinct triangulations, Rust %zu\n", k, k, geogram.size(),
                rust.size());
    CHECK(rust.size() == 1);
  }
}

TEST(planar_heavier_copy_is_the_vertex) {
  Rng rng(71);
  auto c = planar(rng, 40, 0.0);
  for (int i = 0; i < 40; i += 4) c.insert(c.end(), {c[std::size_t(3 * i)], c[std::size_t(3 * i + 1)], 0.01});
  const auto r = tdageom::regular_triangulation_2d(c, false);
  for (int i = 0; i < 40; i += 4) CHECK(r.is_hidden[std::size_t(i)] == 1);
  for (int i = 40; i < 50; ++i) CHECK(r.is_hidden[std::size_t(i)] == 0);
}

TEST(summary) {
  std::printf("  %d of %d comparisons agree, %zu Geogram tetrahedra compared\n", g_agreed, g_compared, g_tets);
  CHECK(g_agreed == g_compared);
}
