// TDD tests for src/geom/alpha_complex.hpp — permissive weighted alpha
// complex (Geogram regular triangulation + our power_sphere primitives,
// GUDHI's MIT-licensed filtration algorithm reimplemented without CGAL).
//
// The oracle is alpha_fixture.hpp, generated from the CGAL-backed WASM build
// by gen_alpha_fixture.mjs: identical simplices, filtrations within 1e-9.
#include "tdd.hpp"

#include "../../src/geom/alpha_complex.hpp"
#include "alpha_fixture.hpp"

#include <algorithm>
#include <cmath>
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

TEST(alpha_degenerate_inputs_throw) {
  // Coplanar / collinear / too-few points: documented error, never a silent
  // empty complex (Geogram needs full-dimensional input).
  std::vector<double> coplanar;
  for (int x = 0; x < 3; ++x)
    for (int y = 0; y < 3; ++y)
      coplanar.insert(coplanar.end(), {double(x), double(y), 0.0, 0.0});
  CHECK_THROWS(weighted_alpha_complex_3d(coplanar));

  std::vector<double> collinear;
  for (int i = 0; i < 6; ++i) collinear.insert(collinear.end(), {double(i), 0, 0, 0});
  CHECK_THROWS(weighted_alpha_complex_3d(collinear));

  CHECK_THROWS(weighted_alpha_complex_3d({0, 0, 0, 0, 1, 0, 0, 0}));  // n = 2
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
