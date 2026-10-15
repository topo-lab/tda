// Records what the vendored Geogram PSM computed, as fixtures for the Rust
// tests that outlive it (rust/tda-core/tests/triangulation_geogram.rs):
//
//   record_geogram <dir>   writes <dir>/geogram_triangulations.tsv and
//                          <dir>/geogram_kfold_signs.tsv
//
// Triangulations: the families of test/native/triangulation_families.hpp at
// per = 100 (900 inputs), through the old wrapper (geogram_oracle.hpp) on
// the path each family names, and 400 planar general-position inputs through
// the old 2D wrapper. Each line holds a digest of the output: FNV-1a 64 over
// the tetrahedra (triangles) with each cell's vertices sorted and the cells
// sorted, as little-endian u32, then one byte per site for the hidden flag.
// Inputs with repeated positions on an unmerged path are not recorded
// (Geogram's choice of copy there was random).
//
// k-fold signs: the inputs of test/native/test_kfold_predicates_geogram.cpp
// (tri_families::kfold_points and kfold_indices),
// per kind (random, lattice, sphere), the FNV-1a 64 of the sequence of signs
// (one byte each, -1/0/1 as 0xff/0/1) of each predicate, and their counts.
//
// Run once, on 2026-10-15, before the PSM was removed; the generators are
// integer and IEEE-double arithmetic only, so the Rust test regenerates the
// same inputs.
#include "../../test/native/geogram_oracle.hpp"
#include "../../test/native/triangulation_families.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace {

struct Fnv {
  std::uint64_t h = 0xcbf29ce484222325ull;
  void byte(std::uint8_t b) {
    h ^= b;
    h *= 0x100000001b3ull;
  }
  void u32(std::uint32_t v) {
    for (int k = 0; k < 4; ++k) byte(std::uint8_t(v >> (8 * k)));
  }
};

template <std::size_t A>
std::uint64_t digest(std::vector<std::array<int, A>> cells, const std::vector<char>& hidden) {
  for (auto& c : cells) std::sort(c.begin(), c.end());
  std::sort(cells.begin(), cells.end());
  Fnv f;
  for (const auto& c : cells)
    for (int v : c) f.u32(std::uint32_t(v));
  for (char h : hidden) f.byte(std::uint8_t(h != 0));
  return f.h;
}

bool has_repeats(const std::vector<double>& c, int stride, int dim) {
  const std::size_t n = c.size() / std::size_t(stride);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = i + 1; j < n; ++j) {
      bool same = true;
      for (int d = 0; d < dim; ++d) same = same && c[i * stride + d] == c[j * stride + d];
      if (same) return true;
    }
  return false;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::fprintf(stderr, "usage: record_geogram <dir>\n");
    return 2;
  }
  const std::string dir = argv[1];
  FILE* tri = std::fopen((dir + "/geogram_triangulations.tsv").c_str(), "w");
  std::fprintf(tri, "# family\tpath\tindex\tsites\tcells\tfnv1a64 (written by benchmarks/triangulation/record_geogram.cpp from the vendored Geogram PSM, 2026-10-15)\n");
  std::string current;
  int index = 0;
  int recorded = 0;
  tri_families::run_families(
      100,
      [&](const std::vector<double>& c, bool det, bool merge) {
        bool negative = false;
        for (std::size_t i = 3; i < c.size(); i += 4) negative = negative || c[i] < 0;
        const char* path = det ? (merge ? "dcech" : "kfold") : (negative ? "real" : "alpha");
        const int i = index++;
        if (!merge && has_repeats(c, 4, 3)) return;
        geogram_oracle::Tri3 g = det && merge ? geogram_oracle::delaunay_triangulation_3d(c)
                                 : det        ? geogram_oracle::regular_triangulation_3d_real_weights(c)
                                 : negative   ? geogram_oracle::regular_triangulation_3d_real_weights(c, false)
                                              : geogram_oracle::regular_triangulation_3d(c);
        std::fprintf(tri, "%s\t%s\t%d\t%zu\t%zu\t%016llx\n", current.c_str(), path, i, c.size() / 4,
                     g.tets.size(), (unsigned long long)digest(g.tets, g.is_hidden));
        ++recorded;
      },
      [](const char*, bool, int) {},
      [&](const char* name, bool) {
        current = name;
        index = 0;
      });
  std::fclose(tri);

  // Planar general position, both paths.
  {
    FILE* out = std::fopen((dir + "/geogram_triangulations.tsv").c_str(), "a");
    tri_families::Rng rng(0x2d0f1e1dull);
    for (int i = 0; i < 400; ++i) {
      const int n = 3 + rng.below(300);
      const double wmax = i % 2 ? 0.02 * rng.next() : 0.0;
      std::vector<double> uvw;
      for (int k = 0; k < n; ++k) {
        const double u = rng.next(), v = rng.next(), w = wmax * rng.next();
        uvw.insert(uvw.end(), {u, v, w});
      }
      const bool det = i % 4 < 2;
      const auto g = geogram_oracle::regular_triangulation_2d(uvw, det, det);
      std::fprintf(out, "planar general position\t%s\t%d\t%d\t%zu\t%016llx\n", det ? "dcech2" : "alpha2", i, n,
                   g.tris.size(), (unsigned long long)digest(g.tris, g.is_hidden));
      ++recorded;
    }
    std::fclose(out);
  }
  std::printf("%d triangulations recorded\n", recorded);

  // k-fold signs.
  geogram_oracle::ensure_initialized();
  FILE* sg = std::fopen((dir + "/geogram_kfold_signs.tsv").c_str(), "w");
  std::fprintf(sg, "# kind\tpredicate\tcount\tfnv1a64 of the signs (written by benchmarks/triangulation/record_geogram.cpp from the vendored Geogram PSM, 2026-10-15)\n");
  const char* kinds[3] = {"random", "lattice", "sphere"};
  for (int kind = 0; kind < 3; ++kind) {
    tri_families::KfoldRng rng{0xc0ffeeull + std::uint64_t(kind)};
    Fnv f[5];
    long long cnt[5] = {0, 0, 0, 0, 0};
    for (int trial = 0; trial < 20000; ++trial) {
      const std::vector<double> pts = tri_families::kfold_points(rng, kind);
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
      const int o = int(GEO::PCK::orient_3d(p(q[0]), p(q[1]), p(q[2]), p(q[3])));
      f[0].byte(std::uint8_t(std::int8_t(o)));
      ++cnt[0];
      if (o != 0 && !same_point) {
        if (o < 0) std::swap(q[0], q[1]);
        f[1].byte(std::uint8_t(std::int8_t(int(GEO::PCK::side4_3d(p(q[0]), p(q[1]), p(q[2]), p(q[3]), p(q[4]))))));
        ++cnt[1];
        f[2].byte(std::uint8_t(std::int8_t(int(GEO::PCK::in_sphere_3d_SOS(p(q[0]), p(q[1]), p(q[2]), p(q[3]), p(q[4]))))));
        ++cnt[2];
      }
      f[3].byte(std::uint8_t(std::int8_t(int(geogram_oracle::dot_diff_sign_exact(p(q[0]), p(q[1]), p(q[2]))))));
      ++cnt[3];
      f[4].byte(std::uint8_t(std::int8_t(int(geogram_oracle::circumcentre_side_sign_exact(p(q[0]), p(q[1]), p(q[2]), p(q[3]))))));
      ++cnt[4];
    }
    const char* names5[5] = {"orient3d", "side4_3d", "in_sphere_3d_sos", "dot_diff_sign", "circumcentre_side_sign"};
    for (int k = 0; k < 5; ++k)
      std::fprintf(sg, "%s\t%s\t%lld\t%016llx\n", kinds[kind], names5[k], cnt[k], (unsigned long long)f[k].h);
  }
  std::fclose(sg);
  std::printf("k-fold signs recorded\n");
  return 0;
}
