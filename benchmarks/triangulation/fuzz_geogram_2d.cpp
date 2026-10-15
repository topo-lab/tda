// The 2D regular triangulation (src/geom/regular_triangulation.hpp, Rust
// since 2026-10-15, with a consistent tie rule) against Geogram's BPOW2d
// (test/native/geogram_oracle.hpp), natively.
//
//   fuzz_geogram_2d [per]     (default 2000)
//
// General position (uniform clouds, weighted or not): the triangulation is
// unique and must agree, on both paths. Lattice subsets (cocircular sites):
// several triangulations are regular and the tie rule picks one, so the two
// may differ; counted, not required. On the Delaunay–Čech path (Morton rank
// as priority, merged) Geogram's output is a function of its input; on the
// alpha path (input index as priority) it followed Geogram's randomized
// insertion order, so "agree" there means "equal to the one call made".
// Exits non-zero only if a general-position input disagrees.
#include "../../src/geom/regular_triangulation.hpp"
#include "../../test/native/geogram_oracle.hpp"
#include "../../test/native/triangulation_families.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <vector>

namespace {

std::set<std::array<int, 3>> canon(const std::vector<std::array<int, 3>>& tris) {
  std::set<std::array<int, 3>> s;
  for (auto t : tris) {
    std::sort(t.begin(), t.end());
    s.insert(t);
  }
  return s;
}

struct Count {
  int inputs = 0, agree = 0;
  std::size_t tris = 0;
};

Count compare(int count, std::uint64_t seed, bool det, bool lattice) {
  tri_families::Rng rng(seed);
  Count c;
  for (int i = 0; i < count; ++i) {
    std::vector<double> uvw;
    if (lattice) {
      const int side = 4 + rng.below(9), n = 4 + rng.below(side * side - 3);
      std::vector<int> cells(std::size_t(side * side));
      for (int k = 0; k < side * side; ++k) cells[std::size_t(k)] = k;
      for (int k = side * side - 1; k > 0; --k) std::swap(cells[std::size_t(k)], cells[std::size_t(rng.below(k + 1))]);
      const bool weighted = i % 2 == 1;
      for (int k = 0; k < n; ++k) {
        const int q = cells[std::size_t(k)];
        uvw.insert(uvw.end(), {double(q % side), double(q / side), weighted ? 0.25 * rng.below(4) : 0.0});
      }
    } else {
      const int n = 3 + rng.below(400);
      const double wmax = i % 2 ? 0.02 * rng.next() : 0.0;
      for (int k = 0; k < n; ++k) {
        const double u = rng.next(), v = rng.next(), w = wmax * rng.next();
        uvw.insert(uvw.end(), {u, v, w});
      }
    }
    const auto r = tdageom::regular_triangulation_2d(uvw, det);
    const auto g = geogram_oracle::regular_triangulation_2d(uvw, det, det);
    ++c.inputs;
    c.agree += canon(r.tris) == canon(g.tris) && r.is_hidden == g.is_hidden;
    c.tris += g.tris.size();
  }
  return c;
}

}  // namespace

int main(int argc, char** argv) {
  const int per = argc > 1 ? std::atoi(argv[1]) : 2000;
  bool ok = true;
  for (const bool lattice : {false, true}) {
    for (const bool det : {true, false}) {
      const Count c = compare(per, 0x5eed2d00ull + (lattice ? 2u : 0u) + (det ? 1u : 0u), det, lattice);
      std::printf("  %-34s %-5s %6d inputs %6d agree %9zu Geogram triangles\n",
                  lattice ? "lattice subsets (cocircular)" : "uniform, weighted or not", det ? "det" : "alpha",
                  c.inputs, c.agree, c.tris);
      if (!lattice && c.agree != c.inputs) ok = false;
    }
  }
  std::printf(ok ? "general position: all agree\n" : "general position: DISAGREEMENT\n");
  return ok ? 0 : 1;
}
