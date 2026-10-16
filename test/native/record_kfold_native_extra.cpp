// Records what the C++ k-fold builder (kfold_cover.hpp) returns on the inputs
// of test_kfold.cpp that rust/tda-core/tests/fixtures/kfold/cpp_builder.tsv
// (record_kfold_fixture.cpp) does not hold, as
// rust/tda-core/tests/fixtures/kfold/cpp_native_extra.tsv, which
// rust/tda-core/tests/kfold_native_ports.rs replays against the Rust builder
// and uses as the inputs of the properties ported from test_kfold.cpp:
//
//   tie/...      equatorial_tie_cloud(24, 0x7e57): the north pole and three
//                points of the equator inside a shell of far points, the
//                exact zero of the |A_on| = 4 side test
//                (kfold_exact_side_test_fires_inside_a_mosaic); its points
//                come from std::cos and std::sin, so the cloud is stored as
//                bits and never regenerated;
//   pruning/...  random_points(40, 424242): the brute force at k = 1..4 and
//                the level sweep at k = 1 (kfold_delaunay1_neighbour_pruning_is_incomplete);
//   shift/...    random_points(30, 0xb90b90): the cloud of
//                kfold_weighted_delaunay_accepts_non_positive_weights (a
//                triangulation property; its k = 1, 2 builds pin the cloud);
//   alpha/...    random_points(40, 0x5eed1234): the cloud of
//                kfold_k1_matches_the_alpha_complex (also in cpp_builder.tsv
//                as "native/alpha k=1");
//   bench/...    the cases of benchmarks/rust_kfold/bench.cpp, which compares
//                the two builders' outputs before timing them (uniform 200
//                and 1000 points at k = 1..4, 3000 points at k = 2, 100 points
//                at k = 8, a jittered FCC packing of 256 points at k = 4, 40
//                near-spherical points at k = 3 through the exact fallback),
//                with that file's generators.
//
// The format is cpp_builder.tsv's (see record_kfold_fixture.cpp): cloud lines
// with the coordinates as IEEE bits, build lines with the outcome (the
// refusal's class and text, or the simplex count and an FNV-1a 64 digest of
// tda_kfold_probe's layout: every double's bits, little-endian).
//
// Build and run (from test/native, after
// `cargo build --manifest-path ../../rust/Cargo.toml -p tda-core-c --release`):
//   clang++ -std=c++17 -O1 -ffp-contract=off -DTDD_SOURCE_DIR="\"$PWD\"" \
//     record_kfold_native_extra.cpp ../../rust/target/release/libtda_core_c.a \
//     -o build/record_kfold_native_extra
//   ./build/record_kfold_native_extra > ../../rust/tda-core/tests/fixtures/kfold/cpp_native_extra.tsv
#include "kfold_cover.hpp"

#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <vector>

namespace {

std::uint64_t bits_of(double x) {
  std::uint64_t u;
  std::memcpy(&u, &x, sizeof u);
  return u;
}

struct Fnv {
  std::uint64_t h = 0xcbf29ce484222325ull;
  void u64(std::uint64_t v) {
    for (int b = 0; b < 8; ++b) {
      h ^= (v >> (8 * b)) & 0xff;
      h *= 0x100000001b3ull;
    }
  }
};

// test_kfold.cpp's generator, verbatim.
std::vector<double> random_points(int n, unsigned long long seed, double scale = 1.0) {
  std::uint64_t st = seed;
  auto rnd = [&st]() {
    st ^= st << 13;
    st ^= st >> 7;
    st ^= st << 17;
    return double(st % 1000000007ull) / 1000000007.0;
  };
  std::vector<double> pts;
  pts.reserve(std::size_t(3 * n));
  for (int i = 0; i < 3 * n; ++i) pts.push_back((rnd() * 2.0 - 1.0) * scale);
  return pts;
}

// test_kfold.cpp's equatorial_tie_cloud, verbatim.
std::vector<double> equatorial_tie_cloud(int shell_points, unsigned long long seed) {
  std::vector<double> pts = {0, 0, 1};
  for (int t = 0; t < 3; ++t) {
    const double a = 2.0 * 3.14159265358979323846 * double(t) / 3.0;
    pts.push_back(std::cos(a));
    pts.push_back(std::sin(a));
    pts.push_back(0.0);
  }
  const std::vector<double> dirs = random_points(shell_points, seed);
  for (int i = 0; i < shell_points; ++i) {
    double v[3] = {dirs[3 * std::size_t(i)], dirs[3 * std::size_t(i) + 1], dirs[3 * std::size_t(i) + 2]};
    double norm = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    if (!(norm > 1e-6)) {
      v[0] = 1;
      v[1] = v[2] = 0;
      norm = 1;
    }
    const double r = 2.0 + double(i % 5) * 0.25;
    for (int d = 0; d < 3; ++d) pts.push_back(v[d] / norm * r);
  }
  return pts;
}

// benchmarks/rust_kfold/bench.cpp's generators, verbatim.
struct BenchRng {
  std::uint64_t s;
  explicit BenchRng(std::uint64_t seed) : s(seed * 0x9e3779b97f4a7c15ull + 0x2545f4914f6cdd1dull) {}
  double uniform() {
    s ^= s >> 12;
    s ^= s << 25;
    s ^= s >> 27;
    return double((s * 0x2545f4914f6cdd1dull) >> 11) / 9007199254740992.0;
  }
};

std::vector<double> bench_uniform(int n, std::uint64_t seed) {
  BenchRng r(seed);
  std::vector<double> p(std::size_t(3 * n));
  for (auto& x : p) x = r.uniform();
  return p;
}

std::vector<double> bench_jittered_fcc(int side, double amp, std::uint64_t seed) {
  BenchRng r(seed);
  std::vector<double> p;
  for (int x = 0; x < side; ++x)
    for (int y = 0; y < side; ++y)
      for (int z = 0; z < side; ++z)
        if ((x + y + z) % 2 == 0) {
          p.push_back(x + (r.uniform() - 0.5) * amp);
          p.push_back(y + (r.uniform() - 0.5) * amp);
          p.push_back(z + (r.uniform() - 0.5) * amp);
        }
  return p;
}

std::vector<double> bench_sphere(int m) {
  std::vector<double> p;
  for (int i = 0; i < m; ++i) {
    const double u = double((i * 37) % 101) / 25 - 2, v = double((i * 59) % 103) / 26 - 2;
    const double s = u * u + v * v + 1;
    p.push_back(2 * u / s);
    p.push_back(2 * v / s);
    p.push_back((u * u + v * v - 1) / s);
  }
  return p;
}

// tda_kfold_probe's layout (record_kfold_fixture.cpp's pack).
std::vector<double> pack(const tdageom::KFoldCoverComplex& c, int k) {
  std::vector<double> out;
  const auto& d = c.diagnostics;
  out.push_back(double(c.mosaic_vertices.size()));
  out.push_back(double(k));
  for (const auto& v : c.mosaic_vertices) {
    for (const int a : v) out.push_back(double(a));
  }
  out.push_back(double(c.simplices.size()));
  std::size_t off = 0;
  out.push_back(0);
  for (const auto& s : c.simplices) {
    off += s.vertices.size();
    out.push_back(double(off));
  }
  for (const auto& s : c.simplices) {
    for (const int v : s.vertices) out.push_back(double(v));
  }
  for (const auto& s : c.simplices) out.push_back(s.filtration);
  out.push_back(double(d.num_mosaic_vertices));
  out.push_back(double(d.num_mosaic_cells));
  for (const std::size_t x : d.mosaic_cells_by_dim) out.push_back(double(x));
  out.push_back(double(d.num_octahedra));
  out.push_back(double(d.num_top_rhomboids));
  out.push_back(double(d.clamped_cells));
  out.push_back(double(d.exact_sign_fallbacks));
  out.push_back(double(d.interval_anomalies));
  out.push_back(double(d.hidden_level_vertices));
  out.push_back(d.used_exact_fallback ? 1.0 : 0.0);
  out.push_back(double(d.duplicate_simplices));
  out.push_back(d.squared_radius_bound);
  out.push_back(double(d.num_points));
  return out;
}

struct Recorder {
  std::map<std::vector<std::uint64_t>, int> ids;
  std::size_t builds = 0, refusals = 0;

  int cloud(const std::vector<double>& coords) {
    std::vector<std::uint64_t> key;
    for (const double x : coords) key.push_back(bits_of(x));
    const auto it = ids.find(key);
    if (it != ids.end()) return it->second;
    const int id = int(ids.size());
    ids.emplace(key, id);
    std::printf("cloud\t%d\t%zu\t", id, key.size());
    for (std::size_t i = 0; i < key.size(); ++i) std::printf(i ? " %016" PRIx64 : "%016" PRIx64, key[i]);
    std::printf("\n");
    return id;
  }

  void build(const std::string& label, const std::vector<double>& coords, int k, bool brute = false) {
    const int id = cloud(coords);
    const double cutoff = INFINITY;
    const int cap = 3, fb_cap = 128;
    std::printf("build\t%d\t%d\t%016" PRIx64 "\t%d\t%d\t%d\t%s\t", id, k, bits_of(cutoff), cap, int(brute), fb_cap,
                label.c_str());
    ++builds;
    try {
      const auto c = brute ? tdageom::kfold_cover_complex_3d_brute_force(coords, k, cutoff, cap)
                           : tdageom::kfold_cover_complex_3d(coords, k, cutoff, cap);
      const std::vector<double> packed = pack(c, k);
      Fnv f;
      for (const double x : packed) f.u64(bits_of(x));
      std::printf("ok\t%zu\t%016" PRIx64 "\n", c.simplices.size(), f.h);
    } catch (const std::invalid_argument& e) {
      ++refusals;
      std::printf("refuse\tinvalid\t%s\n", e.what());
    } catch (const std::length_error& e) {
      ++refusals;
      std::printf("refuse\tlength\t%s\n", e.what());
    }
  }
};

}  // namespace

int main() {
  std::printf("# The C++ k-fold builder's outcomes (test/native/kfold_cover.hpp) on the inputs of\n");
  std::printf("# test/native/test_kfold.cpp that cpp_builder.tsv does not hold. Written by\n");
  std::printf("# test/native/record_kfold_native_extra.cpp (clang++ -std=c++17 -O1 -ffp-contract=off,\n");
  std::printf("# linked with rust/tda-core-c's libtda_core_c.a for the triangulation and exact signs)\n");
  std::printf("# on 2026-10-16 at base commit 9bbbef70; replayed by\n");
  std::printf("# rust/tda-core/tests/kfold_native_ports.rs. Do not edit: re-record from the C++.\n");
  Recorder rec;
  const auto tie = equatorial_tie_cloud(24, 0x7e57ull);
  for (const int k : {1, 2, 3}) rec.build("tie/level", tie, k);
  for (const int k : {2, 3}) rec.build("tie/brute force", tie, k, true);
  const auto pruning = random_points(40, 424242ull);
  rec.build("pruning/level", pruning, 1);
  for (const int k : {1, 2, 3, 4}) rec.build("pruning/brute force", pruning, k, true);
  const auto shift = random_points(30, 0xb90b90ull);
  for (const int k : {1, 2}) rec.build("shift/level", shift, k);
  rec.build("alpha/level", random_points(40, 0x5eed1234ull), 1);
  for (const int n : {200, 1000}) {
    for (int k = 1; k <= 4; ++k) rec.build("bench/uniform " + std::to_string(n), bench_uniform(n, 9000 + std::uint64_t(n)), k);
  }
  rec.build("bench/uniform 3000", bench_uniform(3000, 12000), 2);
  rec.build("bench/uniform 100", bench_uniform(100, 12100), 8);
  rec.build("bench/jittered fcc 8 (256)", bench_jittered_fcc(8, 1e-3, 77), 4);
  rec.build("bench/sphere 40 (exact fallback)", bench_sphere(40), 3);
  std::fprintf(stderr, "%zu clouds, %zu builds, %zu refusals\n", rec.ids.size(), rec.builds, rec.refusals);
  return 0;
}
