// Differential fuzz: the 3D regular triangulation of
// src/geom/regular_triangulation.hpp (the Rust triangulation since
// 2026-10-15) against the Geogram path it replaced
// (test/native/geogram_oracle.hpp), on the families of
// test/native/triangulation_families.hpp. Compared per input: the set of
// finite tetrahedra and the hidden flags. Prints per family the inputs, the
// agreeing inputs and the Geogram tetrahedra compared.
//
//   fuzz_geogram [per]     9 * per inputs; per = 20000 is the 180,000-input
//                          run of research report 01 (default)
//
// Paths: det = Morton rank as priority (k-fold: real weights; Delaunay–Čech:
// merged, non-negative weights), alpha = input index as priority (k-fold
// sites with negative weights take the real-weights entry point with
// deterministic_order = false). Repeated positions appear only on the merged
// path, where Geogram's output is a function of its input.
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

std::set<std::array<int, 4>> canon(const std::vector<std::array<int, 4>>& tets) {
  std::set<std::array<int, 4>> s;
  for (auto t : tets) {
    std::sort(t.begin(), t.end());
    s.insert(t);
  }
  return s;
}

int family_inputs = 0, family_agree = 0;
std::size_t family_tets = 0;
int total_agree = 0;

}  // namespace

int main(int argc, char** argv) {
  const int per = argc > 1 ? std::atoi(argv[1]) : 20000;
  const int total = tri_families::run_families(
      per,
      [](const std::vector<double>& c, bool det, bool merge) {
        bool negative = false;
        for (std::size_t i = 3; i < c.size(); i += 4) negative = negative || c[i] < 0;
        tdageom::RegularTriangulation3D r;
        geogram_oracle::Tri3 g;
        if (det && merge) {
          r = tdageom::delaunay_triangulation_3d(c);
          g = geogram_oracle::delaunay_triangulation_3d(c);
        } else if (det) {
          r = tdageom::regular_triangulation_3d_real_weights(c);
          g = geogram_oracle::regular_triangulation_3d_real_weights(c);
        } else if (negative) {
          r = tdageom::regular_triangulation_3d_real_weights(c, false);
          g = geogram_oracle::regular_triangulation_3d_real_weights(c, false);
        } else {
          r = tdageom::regular_triangulation_3d(c);
          g = geogram_oracle::regular_triangulation_3d(c);
        }
        const bool ok = canon(r.tets) == canon(g.tets) && r.tets.size() == g.tets.size() && r.is_hidden == g.is_hidden;
        ++family_inputs;
        family_agree += ok;
        family_tets += g.tets.size();
        if (!ok) std::printf("    disagreement (n=%zu, %s)\n", c.size() / 4, det ? "det" : "alpha");
      },
      [](const char* name, bool det, int) {
        std::printf("  %-46s %-5s %7d inputs %7d agree %11zu Geogram tetrahedra\n", name, det ? "det" : "alpha",
                    family_inputs, family_agree, family_tets);
        std::fflush(stdout);
        total_agree += family_agree;
        family_inputs = family_agree = 0;
        family_tets = 0;
      });
  std::printf("total: %d of %d inputs agree\n", total_agree, total);
  return total_agree == total ? 0 : 1;
}
