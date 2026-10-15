// Bit-identity of the volume-optimal-cycle merge tree (volume_optimal_cycle.hpp,
// until 2026-10-15 src/geom/, flat input, hash maps) against the implementation
// it replaced, frozen in volume_optimal_reference.hpp.
//
// The failure list these tests answer is written out at the top of
// test/witness_voc.test.mjs (V1-V14); the items checked here are named per
// test. Every result is compared field by field and in order: dimension,
// birth and death bits, found, method, cycle vertices, boundary simplices
// (in their order), volume simplices (in their order), and the order of the
// results themselves.
#include "tdd.hpp"

#include "../../src/geom/alpha_complex.hpp"
#include "volume_optimal_cycle.hpp"
#include "volume_optimal_reference.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <random>
#include <string>
#include <vector>

namespace {

struct Complex {
  std::string name;
  std::vector<std::vector<int>> simplices;
  std::vector<double> values;
  int ambient;
};

std::uint64_t bits(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, sizeof b);
  return b;
}

template <typename A, typename B>
bool same_result(const A& a, const B& b) {
  return a.dimension == b.dimension && bits(a.birth) == bits(b.birth) &&
         bits(a.death) == bits(b.death) && a.found == b.found && a.method == b.method &&
         a.cycle_vertices == b.cycle_vertices && a.cycle_simplices == b.cycle_simplices &&
         a.volume_simplices == b.volume_simplices;
}

std::string error_of(const std::function<void()>& run) {
  try {
    run();
  } catch (const std::exception& e) {
    return e.what();
  }
  return "";
}

// All results, in order, and every single-pair query the reference answers.
bool same_everywhere(const Complex& c) {
  const std::string want_error = error_of([&] {
    volume_optimal_reference::compute_volume_optimal_cycles_merge_tree(c.simplices, c.values, c.ambient);
  });
  const std::string got_error = error_of([&] {
    tdageom::compute_volume_optimal_cycles_merge_tree(c.simplices, c.values, c.ambient);
  });
  if (want_error != got_error) {
    std::printf("  [%s] error '%s', reference '%s'\n", c.name.c_str(), got_error.c_str(), want_error.c_str());
    return false;
  }
  if (!want_error.empty()) return true;
  const auto want = volume_optimal_reference::compute_volume_optimal_cycles_merge_tree(c.simplices, c.values, c.ambient);
  const auto got = tdageom::compute_volume_optimal_cycles_merge_tree(c.simplices, c.values, c.ambient);
  if (got.size() != want.size()) {
    std::printf("  [%s] %zu results, reference %zu\n", c.name.c_str(), got.size(), want.size());
    return false;
  }
  for (std::size_t i = 0; i < got.size(); ++i) {
    if (!same_result(got[i], want[i])) {
      std::printf("  [%s] result %zu differs\n", c.name.c_str(), i);
      return false;
    }
  }
  // Single pairs: every result, moved inside and outside the tolerance, and
  // an absent pair.
  // At most 4 results are queried (the first, the last and two between), so
  // the sanitizer build stays quick; each query recomputes the merge tree.
  std::vector<std::pair<double, double>> queries = {{1e9, 2e9}};
  for (std::size_t k = 0; k < 4 && !want.empty(); ++k) {
    const auto& r = want[k * (want.size() - 1) / 3];
    queries.push_back({r.birth, r.death});
    queries.push_back({r.birth + 5e-10, r.death - 5e-10});
    queries.push_back({r.birth + 2e-9, r.death});
  }
  for (const auto& q : queries) {
    const double b = q.first, d = q.second;
    if (!(d >= b)) continue;
    const auto w1 = volume_optimal_reference::compute_volume_optimal_cycle_merge_tree(c.simplices, c.values, c.ambient, b, d);
    const auto g1 = tdageom::compute_volume_optimal_cycle_merge_tree(c.simplices, c.values, c.ambient, b, d);
    if (!same_result(g1, w1)) {
      std::printf("  [%s] single pair (%.17g, %.17g) differs\n", c.name.c_str(), b, d);
      return false;
    }
  }
  return true;
}

Complex alpha(const std::string& name, int n, std::uint64_t seed, bool planar = false) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0, 1);
  std::vector<double> coords;
  for (int i = 0; i < n; ++i) coords.insert(coords.end(), {u(rng), u(rng), planar ? 0.0 : u(rng), 0.0});
  Complex c{name, {}, {}, planar ? 2 : 3};
  for (const auto& s : tdageom::weighted_alpha_complex_3d(coords)) {
    c.simplices.push_back(s.vertices);
    c.values.push_back(s.filtration);
  }
  return c;
}

void add(Complex& c, std::vector<int> v, double f) {
  c.simplices.push_back(std::move(v));
  c.values.push_back(f);
}

Complex tetra_boundary(const std::string& name, int a, int b, int d3, int e, double offset = 0) {
  Complex c{name, {}, {}, 3};
  const int v[4] = {a, b, d3, e};
  for (int i = 0; i < 4; ++i) add(c, {v[i]}, offset);
  for (int i = 0; i < 4; ++i)
    for (int j = i + 1; j < 4; ++j) add(c, {v[i], v[j]}, offset + 1);
  add(c, {a, b, d3}, offset + 2);
  add(c, {a, b, e}, offset + 2);
  add(c, {a, d3, e}, offset + 2);
  add(c, {b, d3, e}, offset + 3);
  add(c, {a, b, d3, e}, offset + 4);
  return c;
}

Complex shuffled(Complex c, std::uint64_t seed, bool reverse_vertices) {
  std::mt19937_64 rng(seed);
  std::vector<std::size_t> idx(c.simplices.size());
  for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = i;
  std::shuffle(idx.begin(), idx.end(), rng);
  Complex out{c.name + "_shuffled", {}, {}, c.ambient};
  for (const auto i : idx) {
    auto v = c.simplices[i];
    if (reverse_vertices) std::reverse(v.begin(), v.end());
    out.simplices.push_back(v);
    out.values.push_back(c.values[i]);
  }
  return out;
}

// k x k squares, each split on its diagonal; values on a coarse grid (ties).
Complex grid_triangulation(int k, std::uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::uniform_int_distribution<int> step(0, 7);
  auto id = [&](int x, int y) { return y * (k + 1) + x; };
  Complex c{"grid_triangulation_" + std::to_string(k), {}, {}, 2};
  std::map<std::vector<int>, double> value;
  for (int v = 0; v < (k + 1) * (k + 1); ++v) value[{v}] = 0;
  std::vector<std::vector<int>> tris;
  for (int y = 0; y < k; ++y)
    for (int x = 0; x < k; ++x) {
      tris.push_back({id(x, y), id(x + 1, y), id(x + 1, y + 1)});
      tris.push_back({id(x, y), id(x, y + 1), id(x + 1, y + 1)});
    }
  for (auto& t : tris) {
    std::sort(t.begin(), t.end());
    for (int i = 0; i < 3; ++i)
      for (int j = i + 1; j < 3; ++j) {
        std::vector<int> e = {t[i], t[j]};
        if (!value.count(e)) value[e] = 1 + step(rng) / 8.0;
      }
  }
  for (const auto& t : tris) {
    double m = std::max({value[{t[0], t[1]}], value[{t[0], t[2]}], value[{t[1], t[2]}]});
    value[t] = std::max(m, 2 + step(rng) / 8.0);
  }
  for (const auto& [v, f] : value) add(c, v, f);
  return c;
}

}  // namespace

// V1, V3-V7: hand-made complexes, their shuffles, duplicates and ties.
TEST(voc_matches_reference_on_small_complexes) {
  Complex triangle{"triangle", {{0}, {1}, {2}, {0, 1}, {1, 2}, {0, 2}, {0, 1, 2}}, {0, 0, 0, 1, 1, 2, 3}, 2};
  Complex square{"square", {{0}, {1}, {2}, {3}, {0, 1}, {1, 2}, {2, 3}, {0, 3}, {0, 2}, {0, 1, 2}, {0, 2, 3}},
                 {0, 0, 0, 0, 1, 1, 1, 1, 1.5, 2, 3}, 2};
  Complex dup = square;
  dup.name = "square_duplicates";
  add(dup, {0, 2}, 1.5);
  add(dup, {0, 2}, 2.5);
  add(dup, {2, 1, 0}, 2);
  add(dup, {3}, 0);
  Complex twin = tetra_boundary("twin", 0, 1, 2, 3);
  const Complex second = tetra_boundary("", 4, 5, 6, 7);
  twin.simplices.insert(twin.simplices.end(), second.simplices.begin(), second.simplices.end());
  twin.values.insert(twin.values.end(), second.values.begin(), second.values.end());
  Complex triple = twin;
  triple.name = "triple";
  const Complex third = tetra_boundary("", 8, 9, 10, 11);
  triple.simplices.insert(triple.simplices.end(), third.simplices.begin(), third.simplices.end());
  triple.values.insert(triple.values.end(), third.values.begin(), third.values.end());
  Complex ids{"negative_and_large_ids", {}, triangle.values, 2};
  for (const auto& s : triangle.simplices) {
    std::vector<int> v;
    for (int x : s) v.push_back(std::vector<int>{-7, 1073741824, 5}[std::size_t(x)]);
    ids.simplices.push_back(v);
  }
  Complex line{"line", {}, {}, 1};
  std::mt19937_64 rng(3131);
  std::uniform_int_distribution<int> val(0, 1000);
  std::vector<double> vv;
  for (int i = 0; i < 30; ++i) {
    vv.push_back(val(rng) / 1000.0);
    add(line, {i}, vv.back());
  }
  for (int i = 0; i + 1 < 30; ++i) add(line, {i, i + 1}, std::max(vv[i], vv[i + 1]) + 1 + val(rng) / 1000.0);
  for (const auto& c : {triangle, square, dup, tetra_boundary("tetra", 0, 1, 2, 3), twin, triple, ids, line,
                        grid_triangulation(6, 6161), grid_triangulation(9, 99)}) {
    CHECK(same_everywhere(c));
    CHECK(same_everywhere(shuffled(c, 11, false)));
    CHECK(same_everywhere(shuffled(c, 12, true)));
  }
}

// V3, V6, V14: alpha complexes of random clouds (3D, planar), many tied
// zero-persistence merges.
TEST(voc_matches_reference_on_alpha_complexes) {
  for (const auto& c : {alpha("alpha_3d_60", 60, 1), alpha("alpha_3d_200", 200, 2), alpha("alpha_3d_500", 500, 3),
                        alpha("alpha_planar_300", 300, 4, true), alpha("alpha_planar_50", 50, 5, true)}) {
    CHECK(same_everywhere(c));
  }
  CHECK(same_everywhere(shuffled(alpha("alpha_3d_150", 150, 6), 7, true)));
}

// V2: refusals, same messages and same precedence as the reference.
TEST(voc_refusals_match_reference) {
  const std::vector<Complex> bad = {
      {"missing_face", {{0, 1, 2}}, {1}, 2},
      {"face_above_coface", {{0}, {1}, {0, 1}}, {2, 0, 1}, 1},
      {"repeated_vertex", {{0}, {1}, {0, 1}, {0, 0}}, {0, 0, 1, 1}, 2},
      {"above_ambient", {{0}, {1}, {2}, {0, 1}, {0, 2}, {1, 2}, {0, 1, 2}}, {0, 0, 0, 1, 1, 1, 2}, 1},
      {"empty_simplex", {{0}, {1}, {0, 1}, {}}, {0, 0, 1, 1}, 2},
      {"nan", {{0}, {1}, {0, 1}}, {0, std::numeric_limits<double>::quiet_NaN(), 1}, 2},
      {"inf", {{0}, {1}, {0, 1}}, {0, 0, std::numeric_limits<double>::infinity()}, 2},
      {"three_cofaces", {{0}, {1}, {2}, {3}, {4}, {0, 1}, {0, 2}, {1, 2}, {0, 3}, {1, 3}, {0, 4}, {1, 4},
                         {0, 1, 2}, {0, 1, 3}, {0, 1, 4}}, {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2}, 2},
      {"ambient_0", {{0}}, {0}, 0},
      {"size_mismatch", {{0}, {1}}, {0}, 1},
      // several faults at once: the first one the reference reports wins
      {"empty_then_nan", {{}, {0}}, {std::numeric_limits<double>::quiet_NaN(), 0}, 1},
      {"nan_then_repeat", {{0}, {1, 1}}, {std::numeric_limits<double>::quiet_NaN(), 0}, 1},
      {"above_and_missing", {{0, 1, 2}, {0, 1}}, {1, 1}, 1},
      {"missing_and_three", {{0}, {1}, {2}, {3}, {4}, {0, 1}, {0, 2}, {1, 2}, {0, 3}, {1, 3}, {0, 4},
                             {0, 1, 2}, {0, 1, 3}, {0, 1, 4}}, {0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 2, 2, 2}, 2},
  };
  for (const auto& c : bad) {
    const std::string want = error_of([&] {
      volume_optimal_reference::compute_volume_optimal_cycles_merge_tree(c.simplices, c.values, c.ambient);
    });
    const std::string got = error_of([&] {
      tdageom::compute_volume_optimal_cycles_merge_tree(c.simplices, c.values, c.ambient);
    });
    if (got != want) std::printf("  [%s] '%s' vs reference '%s'\n", c.name.c_str(), got.c_str(), want.c_str());
    CHECK(!want.empty());
    CHECK(got == want);
  }
  // Single-pair argument checks.
  const std::vector<std::vector<int>> s = {{0}, {1}, {2}, {0, 1}, {1, 2}, {0, 2}, {0, 1, 2}};
  const std::vector<double> f = {0, 0, 0, 1, 1, 2, 3};
  for (const auto& q : std::vector<std::pair<double, double>>{
           {2, std::numeric_limits<double>::infinity()}, {std::numeric_limits<double>::quiet_NaN(), 3}, {3, 2}}) {
    const double b = q.first, d = q.second;
    const std::string want = error_of([&] { volume_optimal_reference::compute_volume_optimal_cycle_merge_tree(s, f, 2, b, d); });
    const std::string got = error_of([&] { tdageom::compute_volume_optimal_cycle_merge_tree(s, f, 2, b, d); });
    CHECK(!want.empty());
    CHECK(got == want);
  }
}

// V12: empty input and inputs without n-cells return nothing, as before.
TEST(voc_degenerate_inputs_match_reference) {
  const std::vector<Complex> cases = {
      {"empty", {}, {}, 2},
      {"vertices_only", {{0}, {1}, {2}}, {0, 1, 2}, 2},
      {"edges_no_triangles", {{0}, {1}, {2}, {0, 1}, {1, 2}, {0, 2}}, {0, 0, 0, 1, 1, 1}, 2},
      {"single_triangle_r3", {{0}, {1}, {2}, {0, 1}, {1, 2}, {0, 2}, {0, 1, 2}}, {0, 0, 0, 1, 1, 2, 3}, 3},
      {"single_edge_r1", {{0}, {1}, {0, 1}}, {0, 0, 1}, 1},
  };
  for (const auto& c : cases) CHECK(same_everywhere(c));
}
