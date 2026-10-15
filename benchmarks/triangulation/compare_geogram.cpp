// Timing: the 3D regular triangulation of src/geom/regular_triangulation.hpp
// (Rust since 2026-10-15) against the Geogram path it replaced
// (test/native/geogram_oracle.hpp), through the same entry points, natively
// and in wasm (run.sh builds both). Single thread. For each input the two
// alternate in rounds on the same input (the first side alternates between
// rounds), the output sets are compared before any timing, and the median
// time per call is printed.
//
//   compare_geogram [rounds]   (default 11)
//
// Paths: "alpha" = regular_triangulation_3d (Geogram: its randomized BRIO;
// Rust: Morton insertion, input index as priority); "dcech" =
// delaunay_triangulation_3d (Morton order and priority, repeated sites
// merged). Inputs: uniform clouds in the unit cube (weights 0, or uniform in
// [0, 0.002] for the weighted case) and an integer grid (every power test
// ties: the exact path and the perturbation).
#include "../../src/geom/regular_triangulation.hpp"
#include "../../test/native/geogram_oracle.hpp"
#include "../../test/native/triangulation_families.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <string>
#include <vector>

namespace {

double now_ms() {
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

std::set<std::array<int, 4>> canon(const std::vector<std::array<int, 4>>& tets) {
  std::set<std::array<int, 4>> s;
  for (auto t : tets) {
    std::sort(t.begin(), t.end());
    s.insert(t);
  }
  return s;
}

double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

std::size_t call(const std::vector<double>& c, bool alpha, bool rust) {
  if (alpha) return rust ? tdageom::regular_triangulation_3d(c).tets.size() : geogram_oracle::regular_triangulation_3d(c).tets.size();
  return rust ? tdageom::delaunay_triangulation_3d(c).tets.size() : geogram_oracle::delaunay_triangulation_3d(c).tets.size();
}

void run(const std::string& name, const std::vector<double>& c, bool alpha, int rounds) {
  const std::size_t n = c.size() / 4;
  const auto r = alpha ? tdageom::regular_triangulation_3d(c) : tdageom::delaunay_triangulation_3d(c);
  const auto g = alpha ? geogram_oracle::regular_triangulation_3d(c) : geogram_oracle::delaunay_triangulation_3d(c);
  if (canon(r.tets) != canon(g.tets) || r.is_hidden != g.is_hidden) {
    std::printf("%-24s %-5s n=%-7zu OUTPUTS DIFFER, not timed\n", name.c_str(), alpha ? "alpha" : "dcech", n);
    return;
  }
  // Calls per round: about 20 ms on the Geogram side.
  const double t0 = now_ms();
  (void)call(c, alpha, false);
  const double one = std::max(now_ms() - t0, 1e-4);
  const int reps = std::max(1, int(20.0 / one));
  std::vector<double> tg, tr;
  volatile std::size_t sink = 0;
  for (int k = 0; k < rounds; ++k) {
    for (int side = 0; side < 2; ++side) {
      const bool rust = (side == 0) == (k % 2 == 1);
      const double a = now_ms();
      for (int j = 0; j < reps; ++j) sink = sink + call(c, alpha, rust);
      (rust ? tr : tg).push_back((now_ms() - a) / reps);
    }
  }
  const double mg = median(tg), mr = median(tr);
  std::printf("%-24s %-5s n=%-7zu reps=%-5d geogram %10.4f ms  rust %10.4f ms  rust/geogram %.2f\n", name.c_str(),
              alpha ? "alpha" : "dcech", n, reps, mg, mr, mr / mg);
  std::fflush(stdout);
}

}  // namespace

int main(int argc, char** argv) {
  const int rounds = argc > 1 ? std::atoi(argv[1]) : 11;
  for (int n : {10, 300, 10000, 100000}) {
    tri_families::Rng a(7 + std::uint64_t(n)), b(9 + std::uint64_t(n));
    const auto c = tri_families::uniform(a, n, 0.0);
    run("uniform", c, false, rounds);
    run("uniform", c, true, rounds);
    run("uniform weighted", tri_families::uniform(b, n, 0.002), true, rounds);
  }
  run("integer grid 22^3", tri_families::grid(22, 0.0), false, rounds);
  run("integer grid 22^3", tri_families::grid(22, 0.0), true, rounds);
  return 0;
}
