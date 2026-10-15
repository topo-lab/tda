// The landscape kernels on their own, natively (clang++ -O3) or in wasm
// (em++ -O3 -msimd128, run with node): the point-by-point loop the module ran
// until 2026-10-05 (src/persistent_cohomology.cpp at a0addb98, transcribed
// below) against src/geom/landscape.hpp (since 2026-10-15
// test/native/representations_reference.hpp), on the diagram generator of
// benchmarks/python_comparison at the sweep's sizes, levels 1, 2, 5 and 20.
// Prints one line per size and level: microseconds per call (best of 5
// batches of at least 100 ms) and whether the two agree bit for bit.
//
//   clang++ -std=c++17 -O3 -ffp-contract=off kernels.cpp -o kernels && ./kernels
//   em++ -std=c++20 -O3 -msimd128 kernels.cpp -o kernels.js -sENVIRONMENT=node && node kernels.js
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <random>
#include <vector>

#include "../../test/native/representations_reference.hpp"

namespace {

/// The a0addb98 loop: every grid point collects every pair's tent, sorts, reads the level-th.
std::vector<double> old_kernel(const std::vector<double>& bd, std::size_t level, const std::vector<double>& xs) {
  std::vector<double> result;
  result.reserve(xs.size());
  for (double x : xs) {
    std::vector<double> vals;
    vals.reserve(bd.size() / 2);
    for (std::size_t j = 0; j + 1 < bd.size(); j += 2) {
      const double b = bd[j], d = bd[j + 1];
      if (std::isinf(d)) continue;
      if (x > b && x < d) vals.push_back(std::min({x - b, d - x, (d - b) / 2.0}));
    }
    if (vals.empty()) {
      result.push_back(0.0);
      continue;
    }
    std::sort(vals.begin(), vals.end(), std::greater<double>());
    result.push_back(level <= vals.size() ? vals[level - 1] : 0.0);
  }
  return result;
}

template <class F>
double best_us(F f) {
  for (int i = 0; i < 3; ++i) f();
  int reps = 1;
  for (;;) {
    const auto t0 = std::chrono::steady_clock::now();
    for (int r = 0; r < reps; ++r) f();
    const double el = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count();
    if (el > 100000) break;
    reps *= 2;
  }
  double best = 1e300;
  for (int k = 0; k < 5; ++k) {
    const auto t0 = std::chrono::steady_clock::now();
    for (int r = 0; r < reps; ++r) f();
    best = std::min(best, std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count() / reps);
  }
  return best;
}

}  // namespace

int main() {
  std::mt19937_64 rng(20261005);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  std::exponential_distribution<double> exponential(1.0 / 0.08);
  // (pairs, grid points): the representation sweep of benchmarks/python_comparison
  const std::size_t sizes[][2] = {{10, 17}, {30, 33}, {100, 66}, {200, 100}, {1000, 258}, {3000, 492}, {10000, 1000}, {30000, 1910}};
  std::printf("pairs  grid level   old (us)   new (us)   old/new  same\n");
  for (const auto& sz : sizes) {
    const std::size_t n = sz[0], g = sz[1];
    std::vector<double> bd(2 * n), xs(g);
    for (std::size_t j = 0; j < n; ++j) {
      const double b = uniform(rng) * 0.9;
      bd[2 * j] = b;
      bd[2 * j + 1] = b + std::min(exponential(rng), 0.999 - b) + 1e-4;
    }
    for (std::size_t i = 0; i < g; ++i) xs[i] = double(i) / double(g - 1);
    for (std::size_t level : {1u, 2u, 5u, 20u}) {
      std::vector<double> a, b;
      const double t_old = n > 10000 && level != 2 ? -1 : best_us([&] { a = old_kernel(bd, level, xs); });
      const double t_new = best_us([&] { b = tdageom::persistence_landscape(bd.data(), n, level, xs.data(), g); });
      if (t_old < 0) a = old_kernel(bd, level, xs);
      const bool same = a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
      if (t_old < 0) {
        std::printf("%5zu %5zu %5zu %10s %10.2f %9s  %s\n", n, g, level, "-", t_new, "-", same ? "yes" : "NO");
      } else {
        std::printf("%5zu %5zu %5zu %10.1f %10.2f %9.1f  %s\n", n, g, level, t_old, t_new, t_old / t_new, same ? "yes" : "NO");
      }
    }
  }
  return 0;
}
