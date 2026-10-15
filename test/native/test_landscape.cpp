// Native TDD for the landscape kernel of representations_reference.hpp (until
// 2026-10-15 src/geom/landscape.hpp, now the oracle of the Rust port in
// rust/tda-core/src/representations/landscape.rs) — landscapes on a grid.
//
// The oracle is the definition, evaluated point by point the way the module
// did it until 2026-10-05 (src/persistent_cohomology.cpp at a0addb98): every
// grid point t takes the tent min(t - b, d - t, (d - b) / 2) of every finite
// pair with b < t < d, sorts them in descending order and reads the level-th
// (0 if there are fewer). The kernel must return the same doubles, every bit
// (signed zeros included), whatever path it takes. The end-to-end recording
// of a0addb98 through the public API is test/landscape.test.mjs.
//
// Failure list, written before the kernel:
//   N1 a binary search off by one: a tent counted at t = b or t = d, or a
//      point strictly inside (b, d) missed
//   N2 the per-point top-k buffers losing a tie or the order (levels 2..16),
//      or the sweep's selection returning another order statistic (> 16)
//   N3 the sweep's active list dropping or keeping a pair one point too long
//      (swap-removal skipping the element moved into the hole)
//   N4 an unsorted grid evaluated as if sorted, or the values scattered back
//      to the wrong indices; repeated points
//   N5 a level above the number of pairs not giving zeros; level 0 / no pairs
//      / no points not handled
//   N6 -0 where the definition gives +0 (no tent), or a value from a tent of
//      another magnitude (overflow of d - b, subnormal gaps)
//   N7 memory: reads or writes outside the buffers (the suite runs under
//      ASan/UBSan)
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <limits>
#include <random>
#include <vector>

#include "representations_reference.hpp"
#include "tdd.hpp"

namespace {

/// The a0addb98 loop: the definition, point by point.
std::vector<double> reference(const std::vector<double>& bd, std::size_t level, const std::vector<double>& points) {
  std::vector<double> out;
  for (double x : points) {
    std::vector<double> vals;
    for (std::size_t j = 0; j + 1 < bd.size(); j += 2) {
      const double b = bd[j], d = bd[j + 1];
      if (std::isinf(d)) continue;
      if (x > b && x < d) vals.push_back(std::min({x - b, d - x, (d - b) / 2.0}));
    }
    std::sort(vals.begin(), vals.end(), std::greater<double>());
    out.push_back(level >= 1 && level <= vals.size() ? vals[level - 1] : 0.0);
  }
  return out;
}

/// The pairs the kernel takes: finite, birth < death (what the wrapper passes).
std::vector<double> tent_pairs(const std::vector<double>& bd) {
  std::vector<double> out;
  for (std::size_t j = 0; j + 1 < bd.size(); j += 2) {
    if (bd[j] < bd[j + 1] && !std::isinf(bd[j + 1])) {
      out.push_back(bd[j]);
      out.push_back(bd[j + 1]);
    }
  }
  return out;
}

bool same_bits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

void check_case(const std::vector<double>& bd, std::size_t level, const std::vector<double>& points) {
  const std::vector<double> want = reference(bd, level, points);
  const std::vector<double> tp = tent_pairs(bd);
  const std::vector<double> got = tdageom::persistence_landscape(tp.data(), tp.size() / 2, level, points.data(), points.size());
  CHECK(same_bits(got, want));
  if (!same_bits(got, want)) {
    for (std::size_t i = 0; i < want.size() && i < got.size(); ++i) {
      if (std::memcmp(&want[i], &got[i], sizeof(double)) != 0) {
        std::printf("    level %zu point %zu (%.17g): want %.17g got %.17g\n", level, i, points[i], want[i], got[i]);
        break;
      }
    }
  }
}

std::vector<double> linspace(double a, double b, std::size_t g) {
  std::vector<double> out(g);
  for (std::size_t i = 0; i < g; ++i) out[i] = g == 1 ? a : a + (b - a) * double(i) / double(g - 1);
  return out;
}

/// The benchmark's diagram generator (births in [0, 0.9), exponential persistence).
std::vector<double> diagram(std::mt19937_64& rng, std::size_t n) {
  std::uniform_real_distribution<double> u(0.0, 1.0);
  std::exponential_distribution<double> e(1.0 / 0.08);
  std::vector<double> bd;
  for (std::size_t i = 0; i < n; ++i) {
    const double b = u(rng) * 0.9;
    bd.push_back(b);
    bd.push_back(b + std::min(e(rng), 0.999 - b) + 1e-4);
  }
  return bd;
}

}  // namespace

TEST(support_is_open_N1) {
  for (std::size_t level : {1u, 2u, 3u, 17u}) check_case({0, 1}, level, {-1, 0, 0.25, 0.5, 0.75, 1, 2});
  check_case({0.1, 0.3}, 1, {std::nextafter(0.2, 0.0), 0.2, std::nextafter(0.2, 1.0), 0.1, 0.3});
  check_case({0, 0.1, 0.9, 1}, 1, {0.1, 0.5, 0.9});
}

TEST(levels_and_ties_N2) {
  std::vector<double> ties;
  for (int i = 0; i < 50; ++i) { ties.push_back(0); ties.push_back(1); }
  for (int i = 0; i < 50; ++i) { ties.push_back(0.25); ties.push_back(0.75); }
  for (std::size_t level : {1u, 2u, 3u, 15u, 16u, 17u, 18u, 49u, 50u, 51u, 99u, 100u, 101u}) {
    check_case(ties, level, linspace(0, 1, 41));
  }
  std::mt19937_64 rng(11);
  const auto d = diagram(rng, 300);
  for (std::size_t level = 1; level <= 40; ++level) check_case(d, level, linspace(0, 1, 101));
  for (std::size_t level : {64u, 150u, 299u, 300u, 301u}) check_case(d, level, linspace(0, 1, 101));
}

TEST(sweep_removal_N3) {
  // pairs that all end at the same grid point and pairs nested inside others,
  // so the active list loses several entries at once, the last one included
  std::vector<double> bd;
  for (int i = 0; i < 40; ++i) { bd.push_back(0.01 * i); bd.push_back(0.5); }
  for (int i = 0; i < 40; ++i) { bd.push_back(0.5 + 0.005 * i); bd.push_back(0.9 - 0.005 * i); }
  for (std::size_t level : {17u, 20u, 39u, 40u, 41u}) check_case(bd, level, linspace(0, 1, 201));
}

TEST(grids_N4) {
  std::mt19937_64 rng(12);
  const auto d = diagram(rng, 80);
  std::uniform_real_distribution<double> u(-0.1, 1.1);
  for (std::size_t level : {1u, 2u, 5u, 20u}) {
    std::vector<double> unsorted(57);
    for (double& x : unsorted) x = u(rng);
    check_case(d, level, unsorted);
    check_case(d, level, linspace(1, 0, 33));
    check_case(d, level, {0.2, 0.2, 0.2, 0.6, 0.6, 0.1, 0.6});
    check_case(d, level, {0.45});
  }
}

TEST(degenerate_inputs_N5) {
  check_case({}, 1, {0, 0.5, 1});
  check_case({0, 1}, 2, {0.5});
  check_case({0, 1, 0, std::numeric_limits<double>::infinity()}, 1, {0.5});
  check_case({0.5, 0.5}, 1, {0.4, 0.5, 0.6});
  const std::vector<double> tp = {0, 1};
  CHECK(tdageom::persistence_landscape(tp.data(), 1, 1, nullptr, 0).empty());
  const std::vector<double> pts = {0.5};
  const auto zero_level = tdageom::persistence_landscape(tp.data(), 1, 0, pts.data(), 1);
  CHECK(zero_level.size() == 1 && zero_level[0] == 0.0 && !std::signbit(zero_level[0]));
}

TEST(magnitudes_and_zeros_N6) {
  check_case({-5, -1, -3, 2, -0.5, -0.25}, 2, {-4, -3, -2, -1, -0.375, 0, 1});
  check_case({-1.7e308, 1.7e308, -1e308, 1e308}, 2, {-1e308, 0, 1e308, 1.6e308});
  check_case({0, 1e-323, 0, 5e-324, 5e-324, 2e-323}, 1, {5e-324, 1e-323, 1.5e-323});
  check_case({-0.0, 1, -1, 0, 0, 2}, 1, {-0.0, 0.0, 1e-300, -1e-300, 0.5});
}

TEST(random_against_the_definition_N7) {
  std::mt19937_64 rng(13);
  std::uniform_real_distribution<double> u(-0.1, 1.1);
  for (std::size_t n : {1u, 2u, 10u, 30u, 100u, 400u}) {
    for (int trial = 0; trial < 4; ++trial) {
      const auto d = diagram(rng, n);
      for (std::size_t level : {1u, 2u, 3u, 7u, 16u, 17u, 33u}) {
        check_case(d, level, linspace(0, 1, 1 + n / 2));
        std::vector<double> grid(1 + n / 3);
        for (double& x : grid) x = u(rng);
        check_case(d, level, grid);
      }
    }
  }
}

