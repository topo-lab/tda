// TDD tests for src/geom/bottleneck.hpp — exact bottleneck distance without
// CGAL (GUDHI's implementation depends on CGAL's GPL Kd_tree).
//
// Oracle: bottleneck_fixture.hpp generated from the CGAL-backed WASM build.
#include "tdd.hpp"

#include "../../src/geom/bottleneck.hpp"
#include "bottleneck_fixture.hpp"

#include <cmath>
#include <functional>
#include <cstdint>
#include <utility>
#include <vector>

using tdageom::bottleneck_distance;

TEST(bottleneck_symmetry_and_identity) {
  const std::vector<std::pair<double, double>> d1 = {{0, 1}, {0.5, 2}};
  const std::vector<std::pair<double, double>> d2 = {{0.1, 0.9}};
  CHECK_CLOSE(bottleneck_distance(d1, d1), 0.0, 1e-15);
  CHECK_CLOSE(bottleneck_distance(d1, d2), bottleneck_distance(d2, d1), 1e-15);
}

TEST(bottleneck_hand_computed) {
  // One point vs the diagonal: (death - birth) / 2.
  CHECK_CLOSE(bottleneck_distance({{1.0, 3.0}}, {}), 1.0, 1e-15);
  // Two matched points: L-infinity distance.
  CHECK_CLOSE(bottleneck_distance({{0.0, 2.0}}, {{0.1, 2.3}}), 0.3, 1e-12);
  // Matching to the diagonal beats a far real match.
  CHECK_CLOSE(bottleneck_distance({{0.0, 0.2}}, {{5.0, 5.3}}), 0.15, 1e-12);
}

TEST(bottleneck_essentials) {
  const double inf = std::numeric_limits<double>::infinity();
  // Essential pairs match by birth.
  CHECK_CLOSE(bottleneck_distance({{0.0, inf}}, {{0.25, inf}}), 0.25, 1e-15);
  // Mismatched essential counts: infinite distance.
  CHECK(std::isinf(bottleneck_distance({{0.0, inf}}, {})));
}

TEST(bottleneck_matches_cgal_oracle) {
  for (const auto& f : bottleneck_fixture_cases()) {
    const double got = bottleneck_distance(f.d1, f.d2);
    if (std::isinf(f.expected)) {
      if (!std::isinf(got)) {
        std::printf("  case %s: got %.17g, expected inf\n", f.name.c_str(), got);
        CHECK(false);
      }
      continue;
    }
    if (std::fabs(got - f.expected) > 1e-9 * (1.0 + std::fabs(f.expected))) {
      std::printf("  case %s: got %.17g, oracle %.17g\n", f.name.c_str(), got,
                  f.expected);
      CHECK(false);
    }
  }
}

TEST(bottleneck_brute_force_cross_check) {
  // Random small diagrams vs exhaustive assignment search: every point pairs
  // with a partner or retires to the diagonal; minimize the max cost.
  struct Rng {
    std::uint64_t s = 192837465ull;
    double next() {
      s ^= s << 13; s ^= s >> 7; s ^= s << 17;
      return std::fabs(static_cast<double>(static_cast<std::int64_t>(s))) /
             static_cast<double>(INT64_MAX);
    }
  } rng;
  for (int trial = 0; trial < 50; ++trial) {
    const int n1 = trial % 4, n2 = (trial / 4) % 4;
    std::vector<std::pair<double, double>> d1, d2;
    for (int i = 0; i < n1; ++i) {
      const double b = rng.next();
      d1.push_back({b, b + rng.next()});
    }
    for (int i = 0; i < n2; ++i) {
      const double b = rng.next();
      d2.push_back({b, b + rng.next()});
    }
    // Brute force over all partial injective matchings d1 -> d2.
    double best = 1e300;
    std::vector<int> assign(n1, -1);
    const auto diag = [](const std::pair<double, double>& p) {
      return (p.second - p.first) / 2.0;
    };
    const auto linf = [](const std::pair<double, double>& a,
                         const std::pair<double, double>& b) {
      return std::max(std::fabs(a.first - b.first),
                      std::fabs(a.second - b.second));
    };
    std::function<void(int, std::vector<bool>&, double)> rec =
        [&](int i, std::vector<bool>& used, double cur) {
          if (i == n1) {
            for (int j = 0; j < n2; ++j) {
              if (!used[std::size_t(j)]) cur = std::max(cur, diag(d2[std::size_t(j)]));
            }
            best = std::min(best, cur);
            return;
          }
          rec(i + 1, used, std::max(cur, diag(d1[std::size_t(i)])));
          for (int j = 0; j < n2; ++j) {
            if (used[std::size_t(j)]) continue;
            used[std::size_t(j)] = true;
            rec(i + 1, used, std::max(cur, linf(d1[std::size_t(i)], d2[std::size_t(j)])));
            used[std::size_t(j)] = false;
          }
        };
    std::vector<bool> used(std::size_t(n2), false);
    rec(0, used, 0.0);
    CHECK_CLOSE(bottleneck_distance(d1, d2), best, 1e-12);
  }
}
