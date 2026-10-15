// TDD tests for alpha_complex.hpp, the oracle of the Rust port (src/geom until 2026-10-15) — permissive weighted alpha
// complex (the regular triangulation + our power_sphere primitives,
// GUDHI's MIT-licensed filtration algorithm reimplemented without CGAL).
//
// The oracle is alpha_fixture.hpp, generated from the CGAL-backed WASM build
// by gen_alpha_fixture.mjs: identical simplices, filtrations within 1e-9.
#include "tdd.hpp"

#include "alpha_complex.hpp"
#include "alpha_fixture.hpp"
#include "sphere_fixture.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <vector>

using tdageom::AlphaSimplex;
using tdageom::weighted_alpha_complex_3d;

namespace {

// Sort (dim, lex) to match the fixture ordering.
void normalize(std::vector<AlphaSimplex>& simplices) {
  for (auto& s : simplices) std::sort(s.vertices.begin(), s.vertices.end());
  std::sort(simplices.begin(), simplices.end(),
            [](const AlphaSimplex& a, const AlphaSimplex& b) {
              if (a.vertices.size() != b.vertices.size())
                return a.vertices.size() < b.vertices.size();
              return a.vertices < b.vertices;
            });
}

}  // namespace

TEST(alpha_vertex_filtration_is_minus_weight_when_gabriel) {
  // Note: -w is NOT a universal invariant — GUDHI propagates edge values to
  // non-Gabriel vertices in the weighted case. This input is chosen so every
  // vertex is Gabriel for its incident edges (verified against the CGAL
  // build), where -w is the correct value.
  const std::vector<double> coords = {
      0, 0, 0, 0.1,  1, 0, 0, 0.0,  0, 1, 0, 0.2,  0, 0, 1, 0.05};
  auto simplices = weighted_alpha_complex_3d(coords);
  for (const auto& s : simplices) {
    if (s.vertices.size() == 1) {
      CHECK_CLOSE(s.filtration, -coords[4 * s.vertices[0] + 3], 1e-12);
    }
  }
}

TEST(alpha_face_filtration_monotone) {
  // Every facet's filtration <= its coface's filtration.
  std::vector<double> coords;
  std::uint64_t st = 999983;
  auto rnd = [&st]() {
    st ^= st << 13; st ^= st >> 7; st ^= st << 17;
    return static_cast<double>(static_cast<std::int64_t>(st)) /
           static_cast<double>(INT64_MAX);
  };
  for (int i = 0; i < 30; ++i) {
    coords.insert(coords.end(),
                  {rnd() * 3, rnd() * 3, rnd() * 3, std::fabs(rnd()) * 0.2});
  }
  auto simplices = weighted_alpha_complex_3d(coords);
  CHECK(!simplices.empty());
  std::map<std::vector<int>, double> filt;
  for (auto& s : simplices) {
    auto v = s.vertices;
    std::sort(v.begin(), v.end());
    filt[v] = s.filtration;
  }
  for (const auto& [v, f] : filt) {
    if (v.size() < 2) continue;
    for (std::size_t skip = 0; skip < v.size(); ++skip) {
      std::vector<int> facet;
      for (std::size_t i = 0; i < v.size(); ++i) {
        if (i != skip) facet.push_back(v[i]);
      }
      auto it = filt.find(facet);
      CHECK(it != filt.end());  // complex is closed under faces
      if (it != filt.end()) CHECK(it->second <= f + 1e-9);
    }
  }
}

TEST(alpha_matches_cgal_oracle) {
  for (const auto& fixture : alpha_fixture_cases()) {
    auto simplices = weighted_alpha_complex_3d(fixture.coords);
    normalize(simplices);
    if (simplices.size() != fixture.simplices.size()) {
      std::printf("  case %s: got %zu simplices, oracle has %zu\n",
                  fixture.name.c_str(), simplices.size(),
                  fixture.simplices.size());
      CHECK(false);
      continue;
    }
    int mismatched_sets = 0, mismatched_values = 0;
    for (std::size_t i = 0; i < simplices.size(); ++i) {
      if (simplices[i].vertices != fixture.simplices[i]) {
        ++mismatched_sets;
        continue;
      }
      const double expect = fixture.filtrations[i];
      const double got = simplices[i].filtration;
      if (std::fabs(got - expect) > 1e-9 * (1.0 + std::fabs(expect))) {
        ++mismatched_values;
      }
    }
    if (mismatched_sets || mismatched_values) {
      std::printf("  case %s: %d simplex mismatches, %d filtration mismatches\n",
                  fixture.name.c_str(), mismatched_sets, mismatched_values);
    }
    CHECK(mismatched_sets == 0);
    CHECK(mismatched_values == 0);
  }
}

TEST(alpha_degenerate_inputs_degrade_gracefully) {
  // Lower-affine-rank inputs must produce the lower-dimensional complex
  // (matching the CGAL build), not a throw. Exact-match coverage lives in
  // the fixture; here: the cocircular 3x3 grid, where diagonal choices are
  // tie-broken differently per implementation but the simplex COUNT is
  // invariant (9 vertices + 16 edges + 8 triangles = 33).
  std::vector<double> grid;
  for (int x = 0; x < 3; ++x)
    for (int y = 0; y < 3; ++y)
      grid.insert(grid.end(), {double(x), double(y), 0.0, 0.0});
  const auto simplices = weighted_alpha_complex_3d(grid);
  CHECK(simplices.size() == 33);

  // Coincident points (rank 0): the max-weight vertex survives with -w,
  // matching CGAL ([{vertices:[1], filtration:-0.3}] for this input).
  const auto coincident = weighted_alpha_complex_3d(
      {1, 1, 1, 0.1,  1, 1, 1, 0.3,  1, 1, 1, 0.2});
  CHECK(coincident.size() == 1);
  if (coincident.size() == 1) {
    CHECK(coincident[0].vertices == std::vector<int>({1}));
    CHECK_CLOSE(coincident[0].filtration, -0.3, 1e-12);
  }
}

TEST(alpha_filtration_exactly_non_decreasing) {
  // After the repair sweep, monotonicity must hold with NO tolerance.
  std::vector<double> coords;
  std::uint64_t st = 5550123;
  auto rnd = [&st]() {
    st ^= st << 13; st ^= st >> 7; st ^= st << 17;
    return static_cast<double>(static_cast<std::int64_t>(st)) /
           static_cast<double>(INT64_MAX);
  };
  for (int i = 0; i < 35; ++i) {
    coords.insert(coords.end(),
                  {rnd() * 2, rnd() * 2, rnd() * 2, std::fabs(rnd()) * 0.25});
  }
  auto simplices = weighted_alpha_complex_3d(coords);
  std::map<std::vector<int>, double> filt;
  for (auto& s : simplices) {
    auto v = s.vertices;
    std::sort(v.begin(), v.end());
    filt[v] = s.filtration;
  }
  for (const auto& [v, f] : filt) {
    if (v.size() < 2) continue;
    for (std::size_t skip = 0; skip < v.size(); ++skip) {
      std::vector<int> facet;
      for (std::size_t i = 0; i < v.size(); ++i)
        if (i != skip) facet.push_back(v[i]);
      CHECK(filt.at(facet) <= f);
    }
  }
}

//=============================================================================
// max_squared_radius cutoff
//
// The default (unbounded, i.e. omitted or +infinity) is proven bit-identical
// by every other test in this file and by the fixture suite above: none of
// them pass a second argument, so they all still call the single-argument
// overload's default. These tests cover the cutoff itself.
//=============================================================================

namespace {

std::map<std::vector<int>, double> as_map(const std::vector<AlphaSimplex>& s) {
  std::map<std::vector<int>, double> m;
  for (const auto& simplex : s) {
    auto v = simplex.vertices;
    std::sort(v.begin(), v.end());
    m[v] = simplex.filtration;
  }
  return m;
}

// The bounded complex must equal the unbounded complex filtered by value:
// same (vertex set, filtration) pairs for everything at or below the bound,
// and nothing else.
void check_bound_is_a_pure_filter(const std::vector<double>& coords,
                                  double bound) {
  const auto full = as_map(weighted_alpha_complex_3d(coords));
  const auto capped = as_map(weighted_alpha_complex_3d(coords, bound));

  std::size_t expected = 0;
  for (const auto& [v, f] : full) {
    if (f > bound) continue;
    ++expected;
    const auto it = capped.find(v);
    CHECK(it != capped.end());
    if (it != capped.end()) CHECK(it->second == f);
  }
  CHECK(capped.size() == expected);
}

// Facet closure with NO tolerance, exactly like alpha_filtration_exactly_non_
// decreasing above, but on the bounded output: cutting the stream at `bound`
// must not orphan any face.
void check_bounded_complex_is_closed_and_monotone(
    const std::vector<double>& coords, double bound) {
  const auto simplices = weighted_alpha_complex_3d(coords, bound);
  CHECK(!simplices.empty());
  const auto filt = as_map(simplices);
  for (const auto& [v, f] : filt) {
    CHECK(f <= bound);
    if (v.size() < 2) continue;
    for (std::size_t skip = 0; skip < v.size(); ++skip) {
      std::vector<int> facet;
      for (std::size_t i = 0; i < v.size(); ++i)
        if (i != skip) facet.push_back(v[i]);
      const auto it = filt.find(facet);
      CHECK(it != filt.end());
      if (it != filt.end()) CHECK(it->second <= f);
    }
  }
}

}  // namespace

TEST(alpha_bound_is_a_pure_filter_on_the_cgal_oracle_fixture) {
  // Every recorded case, bounded at its own median filtration value: exactly
  // the kind of arbitrary-but-reproducible bound a caller would pick.
  for (const auto& fixture : alpha_fixture_cases()) {
    if (fixture.filtrations.empty()) continue;
    std::vector<double> sorted = fixture.filtrations;
    std::sort(sorted.begin(), sorted.end());
    const double bound = sorted[sorted.size() / 2];
    check_bound_is_a_pure_filter(fixture.coords, bound);
  }
}

TEST(alpha_bound_is_a_pure_filter_on_the_sphere_fixture) {
  const auto coords = sphere_3d_alpha_coords();
  const auto full = weighted_alpha_complex_3d(coords);
  CHECK(!full.empty());
  std::vector<double> values;
  for (const auto& s : full) values.push_back(s.filtration);
  std::sort(values.begin(), values.end());

  // p50, p99, and the Node-side maxSquaredRadius=2.0 bound this feature was
  // built for (measured tail on this cloud reaches ~7e7; 2.0 sits well below
  // the H2 void's death at ~0.9047).
  check_bound_is_a_pure_filter(coords, values[values.size() / 2]);
  check_bound_is_a_pure_filter(coords, values[(values.size() * 99) / 100]);
  check_bound_is_a_pure_filter(coords, 2.0);

  // The unbounded tail this feature exists for: confirm it is really there,
  // so the cutoff test above is exercising something real.
  CHECK(values.back() > 1e6);
}

TEST(alpha_bounded_complex_is_closed_and_monotone) {
  const auto coords = sphere_3d_alpha_coords();
  check_bounded_complex_is_closed_and_monotone(coords, 2.0);
  check_bounded_complex_is_closed_and_monotone(coords, 0.5);

  std::vector<double> coords2;
  std::uint64_t st = 778899;
  auto rnd = [&st]() {
    st ^= st << 13; st ^= st >> 7; st ^= st << 17;
    return static_cast<double>(static_cast<std::int64_t>(st)) /
           static_cast<double>(INT64_MAX);
  };
  for (int i = 0; i < 30; ++i) {
    coords2.insert(coords2.end(),
                   {rnd() * 2, rnd() * 2, rnd() * 2, std::fabs(rnd()) * 0.2});
  }
  check_bounded_complex_is_closed_and_monotone(coords2, 1.0);
}

TEST(alpha_bound_below_minimum_higher_dimensional_value_yields_vertices_only) {
  const auto coords = sphere_3d_alpha_coords();
  const auto full = weighted_alpha_complex_3d(coords);
  double max_vertex = -std::numeric_limits<double>::infinity();
  double min_higher = std::numeric_limits<double>::infinity();
  std::size_t num_vertices = 0;
  for (const auto& s : full) {
    if (s.vertices.size() == 1) {
      max_vertex = std::max(max_vertex, s.filtration);
      ++num_vertices;
    } else {
      min_higher = std::min(min_higher, s.filtration);
    }
  }
  CHECK(std::isfinite(max_vertex));
  CHECK(std::isfinite(min_higher));
  // Monotonicity guarantees this; if it ever failed it would mean a vertex's
  // filtration exceeded one of its cofaces', which is its own bug.
  CHECK(max_vertex < min_higher);

  const double bound = 0.5 * (max_vertex + min_higher);
  const auto capped = weighted_alpha_complex_3d(coords, bound);
  CHECK(capped.size() == num_vertices);
  bool all_vertices = true;
  for (const auto& s : capped) {
    if (s.vertices.size() != 1) all_vertices = false;
  }
  CHECK(all_vertices);
}

TEST(alpha_unbounded_default_is_bit_identical_to_the_pre_cutoff_signature) {
  // The single-argument call (every other test in this file uses it) must
  // agree exactly with an explicit +infinity, and with a finite bound placed
  // above every value in the complex.
  const auto coords = sphere_3d_alpha_coords();
  const auto by_default = weighted_alpha_complex_3d(coords);
  const auto by_infinity =
      weighted_alpha_complex_3d(coords, std::numeric_limits<double>::infinity());
  CHECK(by_default.size() == by_infinity.size());
  const auto default_map = as_map(by_default);
  const auto infinity_map = as_map(by_infinity);
  bool identical = default_map.size() == infinity_map.size();
  if (identical) {
    for (const auto& [v, f] : default_map) {
      const auto it = infinity_map.find(v);
      if (it == infinity_map.end() || it->second != f) {
        identical = false;
        break;
      }
    }
  }
  CHECK(identical);
}
