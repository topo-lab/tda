// The k-fold cover's exact signs (rust/tda-core/src/triangulation:
// predicates.rs, exact.rs, through src/geom/kfold_cover.hpp's C ABI
// declarations) against the Geogram code they replaced on 2026-10-15
// (geogram_oracle.hpp): PCK::orient_3d, PCK::side4_3d (exact, no
// perturbation), PCK::in_sphere_3d_SOS (Geogram's perturbation, priorities by
// address, here the index in one array), and the two expansion_nt signs of
// the side tests. Every sign must be equal, on random points, on points of a
// small integer lattice (exact ties everywhere) and on points of a sphere
// rounded to doubles (near ties): tri_families::kfold_points.
#include "tdd.hpp"

#include "../../src/geom/kfold_cover.hpp"
#include "geogram_oracle.hpp"
#include "triangulation_families.hpp"

#include <cstdint>
#include <cstdio>
#include <vector>


TEST(kfold_predicates_equal_geogram) {
  geogram_oracle::ensure_initialized();
  const char* names[3] = {"random", "4^3 lattice", "sphere"};
  long long orient = 0, side4 = 0, insphere = 0, dots = 0, circ = 0, zeros = 0, sos_ties = 0;
  int diff = 0;
  for (int kind = 0; kind < 3; ++kind) {
    tri_families::KfoldRng rng{0xc0ffeeull + std::uint64_t(kind)};
    for (int trial = 0; trial < 20000; ++trial) {
      const auto pts = tri_families::kfold_points(rng, kind);
      const auto p = [&](int i) { return pts.data() + 3 * i; };
      std::array<int, 5> q = tri_families::kfold_indices(rng);
      bool distinct = true;
      for (int a = 0; a < 5; ++a)
        for (int b = a + 1; b < 5; ++b) distinct = distinct && q[a] != q[b];
      if (!distinct) continue;
      bool same_point = false;
      for (int a = 0; a < 5; ++a)
        for (int b = a + 1; b < 5; ++b)
          same_point = same_point || (p(q[a])[0] == p(q[b])[0] && p(q[a])[1] == p(q[b])[1] && p(q[a])[2] == p(q[b])[2]);
      const int o = tda_orient3d(p(q[0]), p(q[1]), p(q[2]), p(q[3]));
      diff += o != int(GEO::PCK::orient_3d(p(q[0]), p(q[1]), p(q[2]), p(q[3])));
      ++orient;
      if (o != 0 && !same_point) {
        if (o < 0) std::swap(q[0], q[1]);
        const int s = tda_side4_3d(p(q[0]), p(q[1]), p(q[2]), p(q[3]), p(q[4]));
        diff += s != int(GEO::PCK::side4_3d(p(q[0]), p(q[1]), p(q[2]), p(q[3]), p(q[4])));
        zeros += s == 0;
        ++side4;
        const int in = tda_in_sphere_3d_sos(p(q[0]), p(q[1]), p(q[2]), p(q[3]), p(q[4]), std::uint32_t(q[0]),
                                            std::uint32_t(q[1]), std::uint32_t(q[2]), std::uint32_t(q[3]),
                                            std::uint32_t(q[4]));
        diff += in != int(GEO::PCK::in_sphere_3d_SOS(p(q[0]), p(q[1]), p(q[2]), p(q[3]), p(q[4])));
        sos_ties += s == 0;
        ++insphere;
      }
      diff += tda_dot_diff_sign(p(q[0]), p(q[1]), p(q[2])) !=
              int(geogram_oracle::dot_diff_sign_exact(p(q[0]), p(q[1]), p(q[2])));
      ++dots;
      diff += tda_circumcentre_side_sign(p(q[0]), p(q[1]), p(q[2]), p(q[3])) !=
              int(geogram_oracle::circumcentre_side_sign_exact(p(q[0]), p(q[1]), p(q[2]), p(q[3])));
      ++circ;
    }
    std::printf("  %s: done\n", names[kind]);
  }
  std::printf("  orient_3d %lld, side4_3d %lld (%lld exact zeros), in_sphere_3d_SOS %lld (%lld decided by the "
              "perturbation), dot %lld, circumcentre %lld: %d differ\n",
              orient, side4, zeros, insphere, sos_ties, dots, circ, diff);
  CHECK(diff == 0);
  CHECK(zeros > 1000);
}
