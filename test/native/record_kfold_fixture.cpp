// Records what the C++ k-fold builder (kfold_cover.hpp, the oracle of
// rust/tda-core/src/kfold) returns on the inputs of the native k-fold tests,
// as rust/tda-core/tests/fixtures/kfold/cpp_builder.tsv, which
// rust/tda-core/tests/kfold_cpp_builder.rs replays against the Rust builder
// without the C++. The C++ leaves main when the migration ends; this file
// and the fixture keep its outputs.
//
// Inputs, in this order:
//   diff/...     the corpora of test_rust_kfold.cpp (the native differential)
//                at TDA_RECORD_SCALE (default 2), the same generators, seeds
//                and loops, minus the one documented difference (three or
//                more copies of one position);
//   native/...   the inputs of test_kfold.cpp (random clouds, flat and
//                coincident input, the exact rectangle, the 5^3 and 4^3
//                grids, the Explorer's bundled sphere with the fallback cap
//                at 128 and 50, the rhomboidtiling fixture's clouds);
//   k1/...       clouds whose exact fallback met in-sphere signs outside
//                the range where expansion arithmetic is exact (integer
//                spheres with tangential perturbations of 1e-100 to 1e-300,
//                centre exactly 0; finding K1 of report 17); since #50 most
//                are refused by the range check;
//   range/...    #50's range check (the cloud of finding K1b, the finest bit
//                around 2^-176 of the largest coordinate, a coordinate at
//                2^1021) and near-spheres scaled by 2^±300..900 through the
//                exact fallback (the scaled orientation).
//
// Format (tab-separated, '#' starts a comment line):
//   cloud <id> <n doubles> <the doubles as 16-digit hex IEEE bits ...>
//   build <cloud id> <k> <cutoff bits> <max_simplex_dim> <brute 0/1>
//         <fallback cap> <label> ok <simplices> <fnv1a64 of the packed result>
//   build ... <label> refuse <invalid|length|other> <message>
// The packed result is tda_kfold_probe's layout (rust/tda-core-c/src/kfold.rs
// `packed`): every double's bits, little-endian, into FNV-1a 64.
//
// Build and run (from test/native; the C++ calls the Rust triangulation and
// exact signs through libtda_core_c.a, as in run.sh):
//   cargo build --manifest-path ../../rust/Cargo.toml -p tda-core-c --release
//   clang++ -std=c++17 -O2 -ffp-contract=off -DTDD_SOURCE_DIR="\"$PWD\"" \
//     record_kfold_fixture.cpp ../../rust/target/release/libtda_core_c.a \
//     -o build/record_kfold_fixture
//   ./build/record_kfold_fixture > ../../rust/tda-core/tests/fixtures/kfold/cpp_builder.tsv
#include "kfold_bundled_sphere_fixture.hpp"
#include "kfold_cover.hpp"
#include "kfold_fixture.hpp"

#include <algorithm>
#include <array>
#include <cinttypes>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <vector>

namespace {

int scale() {
  const char* s = std::getenv("TDA_RECORD_SCALE");
  const int v = s ? std::atoi(s) : 2;
  return v > 0 ? v : 1;
}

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
  std::size_t builds = 0, refusals = 0, simplices = 0;

  int cloud(const std::vector<double>& coords) {
    std::vector<std::uint64_t> key;
    key.reserve(coords.size());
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

  void build(const std::string& label, const std::vector<double>& coords, int k, double cutoff = INFINITY,
             int cap = 3, bool brute = false, int fb_cap = 128) {
    const int id = cloud(coords);
    std::printf("build\t%d\t%d\t%016" PRIx64 "\t%d\t%d\t%d\t%s\t", id, k, bits_of(cutoff), cap, int(brute), fb_cap,
                label.c_str());
    const int saved = tdageom::detail_kfold::exact_fallback_max_points();
    tdageom::detail_kfold::exact_fallback_max_points() = fb_cap;
    std::string cls, message;
    std::vector<double> packed;
    try {
      const auto c = brute ? tdageom::kfold_cover_complex_3d_brute_force(coords, k, cutoff, cap)
                           : tdageom::kfold_cover_complex_3d(coords, k, cutoff, cap);
      packed = pack(c, k);
      simplices += c.simplices.size();
    } catch (const std::invalid_argument& e) {
      cls = "invalid";
      message = e.what();
    } catch (const std::length_error& e) {
      cls = "length";
      message = e.what();
    } catch (const std::exception& e) {
      cls = "other";
      message = e.what();
    }
    tdageom::detail_kfold::exact_fallback_max_points() = saved;
    ++builds;
    if (!cls.empty()) {
      ++refusals;
      for (const char ch : message) {
        if (ch == '\t' || ch == '\n') {
          std::fprintf(stderr, "a message holds a tab or a newline: %s\n", message.c_str());
          std::exit(1);
        }
      }
      std::printf("refuse\t%s\t%s\n", cls.c_str(), message.c_str());
      return;
    }
    Fnv f;
    for (const double x : packed) f.u64(bits_of(x));
    const std::size_t mosaic = std::size_t(packed[0]) * std::size_t(packed[1]);
    std::printf("ok\t%zu\t%016" PRIx64 "\n", std::size_t(packed[2 + mosaic]), f.h);
  }
};

// ---- the generators of test_rust_kfold.cpp -----------------------------------

struct Rng {
  std::uint64_t s;
  explicit Rng(std::uint64_t seed) : s(seed * 0x9e3779b97f4a7c15ull + 0x2545f4914f6cdd1dull) {}
  std::uint64_t bits() {
    s ^= s >> 12;
    s ^= s << 25;
    s ^= s >> 27;
    return s * 0x2545f4914f6cdd1dull;
  }
  double uniform() { return double(bits() >> 11) / 9007199254740992.0; }
  int below(int n) { return int(bits() % std::uint64_t(n)); }
};

std::vector<double> uniform(Rng& r, int n, double s = 1.0, double off = 0.0) {
  std::vector<double> p(std::size_t(3 * n));
  for (auto& x : p) x = off + s * r.uniform();
  return p;
}

std::vector<double> grid(int side, double step = 1.0) {
  std::vector<double> p;
  for (int x = 0; x < side; ++x)
    for (int y = 0; y < side; ++y)
      for (int z = 0; z < side; ++z) {
        p.push_back(step * x);
        p.push_back(step * y);
        p.push_back(step * z);
      }
  return p;
}

std::vector<double> jittered(std::vector<double> p, Rng& r, double amp) {
  for (auto& x : p) x += (r.uniform() - 0.5) * amp;
  return p;
}

std::vector<double> fcc(int side) {
  std::vector<double> p;
  for (int x = 0; x < side; ++x)
    for (int y = 0; y < side; ++y)
      for (int z = 0; z < side; ++z)
        if ((x + y + z) % 2 == 0) {
          p.push_back(x);
          p.push_back(y);
          p.push_back(z);
        }
  return p;
}

std::vector<double> sphere(int m, int a, int b) {
  std::vector<double> p;
  for (int i = 0; i < m; ++i) {
    const double u = double((i * a) % 101) / 25 - 2, v = double((i * b) % 103) / 26 - 2;
    const double s = u * u + v * v + 1;
    p.push_back(2 * u / s);
    p.push_back(2 * v / s);
    p.push_back((u * u + v * v - 1) / s);
  }
  return p;
}

std::vector<double> lattice_subset(Rng& r, int side, int n) {
  std::vector<int> cells(std::size_t(side * side * side));
  for (std::size_t i = 0; i < cells.size(); ++i) cells[i] = int(i);
  for (std::size_t i = cells.size() - 1; i > 0; --i) std::swap(cells[i], cells[std::size_t(r.below(int(i) + 1))]);
  std::vector<double> p;
  for (int i = 0; i < n; ++i) {
    const int c = cells[std::size_t(i)];
    p.push_back(c % side);
    p.push_back((c / side) % side);
    p.push_back(c / side / side);
  }
  return p;
}

// ---- test_kfold.cpp's generator ----------------------------------------------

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

// ---- the corpora -------------------------------------------------------------

void differential(Recorder& rec) {
  const int s = scale();
  {  // rust_kfold_equals_the_cpp_builder_in_general_position
    Rng r(1);
    for (int rep = 0; rep < 3 * s; ++rep) {
      const int n = 5 + r.below(56);
      const auto p = uniform(r, n);
      for (int k = 1; k <= 6 && k <= n - 3; ++k) rec.build("diff/uniform", p, k);
    }
    for (int rep = 0; rep < s; ++rep) {
      const int n = 10 + r.below(40);
      std::vector<double> g(std::size_t(3 * n));
      for (auto& x : g) x = r.uniform() + r.uniform() + r.uniform() - 1.5;
      std::vector<double> an = uniform(r, n);
      for (std::size_t i = 0; i < an.size(); ++i) an[i] *= (i % 3 == 0 ? 1e-3 : i % 3 == 1 ? 1.0 : 1e3);
      const double scales[] = {1e-150, 1e-40, 1e-8, 1e8, 1e40, 1e150, 1e153};
      const double offsets[] = {1e3, 1e6, 1e9, 1e12};
      const auto u = uniform(r, n);
      for (int k = 1; k <= 4; ++k) {
        rec.build("diff/clustered", g, k);
        rec.build("diff/anisotropic", an, k);
        std::vector<double> sc = u;
        const double f = scales[r.below(7)];
        for (auto& x : sc) x *= f;
        rec.build("diff/scaled", sc, k);
        std::vector<double> of = u;
        const double o = offsets[r.below(4)];
        for (auto& x : of) x += o;
        rec.build("diff/offset", of, k);
      }
    }
    for (int rep = 0; rep < s; ++rep) {
      const int n = 26 + r.below(14);
      const auto p = uniform(r, n);
      for (const int k : {12, 17, n - 4}) rec.build("diff/large k", p, k);
    }
  }
  {  // rust_kfold_equals_the_cpp_builder_with_cutoffs_and_caps
    Rng r(2);
    for (int rep = 0; rep < 2 * s; ++rep) {
      const int n = 12 + r.below(30);
      const auto p = uniform(r, n);
      for (int k = 1; k <= 4; ++k) {
        for (const double cut : {1e-300, 0.001, 0.01, 0.05, 0.2, 1.0}) rec.build("diff/cutoff", p, k, cut);
        for (int cap = -1; cap <= 4; ++cap) rec.build("diff/cap", p, k, INFINITY, cap);
        rec.build("diff/cutoff and cap", p, k, 0.03, 1 + r.below(2));
      }
    }
  }
  {  // rust_kfold_equals_the_cpp_builder_on_lattices_and_near_spheres
    Rng r(3);
    const std::vector<double> tie_lattice = {
        0, 0, 0, 2, 4, 1, 2, 2, 4, 3, 0, 3, 3, 0, 4, 4, 0, 3, 2, 0, 3, 3, 0, 0, 2, 0, 0, 3, 3, 2,
        2, 1, 0, 3, 4, 0, 0, 1, 0, 4, 3, 1, 2, 1, 3, 3, 0, 2, 4, 2, 1, 3, 3, 0, 0, 0, 3, 1, 1, 3,
        3, 3, 3, 3, 3, 1, 4, 3, 3, 0, 0, 2, 3, 0, 1, 0, 3, 1, 0, 3, 3, 0, 2, 4, 1, 2, 0, 0, 2, 3};
    rec.build("diff/tie lattice", tie_lattice, 1);
    const std::vector<double> zero_beyond_depth = {
        0, -1, -2, -4, 4, -5, -6, 1, 3, 4, 6, -3, -4, 4, 4, -3, 2, 0, -2, -3, 5, 5, 3, 4,
        4, -5, 4, 6, -1, 1, -5, 3, 5, -3, -6, 6, 1, 8, -4, 3, 6, 6, -6, -3, 6, 4, 4, -7};
    for (int k = 3; k <= 7; ++k) rec.build("diff/zero beyond depth k", zero_beyond_depth, k);
    for (int k = 1; k <= 4; ++k) {
      rec.build("diff/grid 3^3", grid(3), k);
      rec.build("diff/grid 2^3", grid(2), k);
      rec.build("diff/fcc 4", fcc(4), k);
    }
    for (int rep = 0; rep < s; ++rep) {
      for (const double amp : {1e-2, 1e-4, 1e-6, 1e-9, 1e-12, 1e-14}) {
        const auto g = jittered(grid(3), r, amp);
        const auto f = jittered(fcc(4), r, amp);
        for (int k = 1; k <= 3; ++k) {
          rec.build("diff/jittered grid", g, k);
          rec.build("diff/jittered fcc", f, k);
        }
      }
      for (int k = 1; k <= 3; ++k) {
        rec.build("diff/lattice subset 5^3", lattice_subset(r, 5, 12 + r.below(30)), k);
        rec.build("diff/lattice subset 9^3", lattice_subset(r, 9, 12 + r.below(40)), k);
      }
    }
    for (int rep = 0; rep < s; ++rep) {
      const int m = 8 + r.below(23);
      const auto sp = sphere(m, 7 + 2 * r.below(40), 11 + 2 * r.below(40));
      for (int k = 1; k <= 4 && k <= m - 3; ++k) {
        rec.build("diff/sphere", sp, k);
        rec.build("diff/sphere, fallback cap 10", sp, k, INFINITY, 3, false, 10);
      }
    }
  }
  {  // rust_kfold_brute_force_equals_the_cpp_brute_force
    Rng r(4);
    for (int rep = 0; rep < s; ++rep) {
      const int n = 6 + r.below(14);
      const auto p = uniform(r, n);
      const auto g = jittered(grid(2), r, 1e-9);
      for (int k = 1; k <= 4 && k <= n - 3; ++k) {
        rec.build("diff/brute force uniform", p, k, INFINITY, 3, true);
        rec.build("diff/brute force cube", g, k <= 5 ? k : 1, INFINITY, 3, true);
        rec.build("diff/brute force grid 2^3", grid(2), k, INFINITY, 3, true);
      }
    }
  }
  {  // rust_kfold_refuses_like_the_cpp_builder
    Rng r(5);
    const auto p = uniform(r, 20);
    for (const int k : {INT_MIN, -1, 0, 17, 18, INT_MAX}) rec.build("diff/k", p, k);
    rec.build("diff/empty", {}, 1);
    rec.build("diff/ragged", std::vector<double>(p.begin(), p.end() - 1), 1);
    std::vector<double> plane = p, line, same;
    for (std::size_t i = 2; i < plane.size(); i += 3) plane[i] = 0.25;
    for (int i = 0; i < 10; ++i) {
      line.insert(line.end(), {double(i), 2.0 * i, -3.0 * i});
      same.insert(same.end(), {1.0, 2.0, 3.0});
    }
    for (const double th : {1e-13, 1e-11, 1.5e-11, 2e-11, 3e-11, 5e-11, 1e-10, 1e-9}) {
      std::vector<double> slab = p;
      for (std::size_t i = 2; i < slab.size(); i += 3) slab[i] *= th;
      rec.build("diff/slab", slab, 1);
      rec.build("diff/slab", slab, 2);
    }
    rec.build("diff/plane", plane, 1);
    rec.build("diff/rank tie", {5, 0, 0, 0, 5, 0, -4, -3, 0, -5, 0, 0, 1, 2, 7e-11}, 1);
    rec.build("diff/rank tie", {5, 0, 0, -4, -3, 0, 3, -4, 0, -5, 0, 0, 1, 2, 6.2e-11}, 1);
    rec.build("diff/rank tie", {5, 0, 0, -3, 4, 0, 3, -4, 0, -5, 0, 0, 1, 2, 7.8230428862e-11}, 1);
    rec.build("diff/line", line, 1);
    rec.build("diff/same", same, 1);
    for (const double bad : {double(NAN), double(INFINITY), -double(INFINITY), 1e300, -1e300}) {
      std::vector<double> q = p;
      q[std::size_t(r.below(int(q.size())))] = bad;
      rec.build("diff/non-finite or huge", q, 1);
      rec.build("diff/non-finite or huge", q, 2);
    }
    for (int rep = 0; rep < 20 * s; ++rep) {
      const int n = 6 + r.below(rep % 2 == 0 ? 20 : 300);
      const auto base = uniform(r, n);
      auto q = base;
      const int copies = 1 + r.below(3);
      for (int c = 0; c < copies; ++c) {
        const int from = c * (n / 3) + r.below(n / 3);
        const int at = r.below(int(q.size() / 3) + 1);
        const std::vector<double> row(base.begin() + 3 * from, base.begin() + 3 * from + 3);
        q.insert(q.begin() + 3 * at, row.begin(), row.end());
      }
      rec.build("diff/coincident pairs", q, 1 + r.below(2));
    }
  }
  {  // rust_kfold_equals_the_cpp_builder_on_larger_clouds
    Rng r(6);
    for (int rep = 0; rep < s; ++rep) {
      const int n = 100 + r.below(100 * std::min(s, 3));
      const auto p = uniform(r, n);
      for (int k = 1; k <= 3; ++k) rec.build("diff/larger", p, k);
    }
  }
}

void native_suite(Recorder& rec) {
  rec.build("native/alpha k=1", random_points(40, 0x5eed1234ull), 1);
  for (const int n : {12, 18, 25}) {
    for (const int k : {1, 2, 3}) {
      const auto pts = random_points(n, 0xabcdef00ull + std::uint64_t(n * 31 + k));
      rec.build("native/small n", pts, k);
      rec.build("native/small n brute force", pts, k, INFINITY, 3, true);
    }
  }
  for (const int k : {1, 2, 3, 4}) rec.build("native/closed and monotone", random_points(60, 0x1122334455ull), k);
  for (const int k : {1, 2, 3}) rec.build("native/k-subsets", random_points(30, 0x777ull), k);
  {
    std::vector<double> flat;
    for (int i = 0; i < 10; ++i)
      for (int j = 0; j < 10; ++j) flat.insert(flat.end(), {double(i), double(j), 0.0});
    rec.build("native/flat", flat, 2);
    const auto pts = random_points(10, 0x424242ull);
    for (const int k : {0, 8, INT_MAX}) rec.build("native/k out of range", pts, k);
    rec.build("native/two coordinates", {1.0, 2.0}, 1);
  }
  {
    std::vector<double> dup = random_points(20, 0xd00dull);
    for (int d = 0; d < 3; ++d) dup[3 * 19 + std::size_t(d)] = dup[3 * 3 + std::size_t(d)];
    rec.build("native/coincident", dup, 1);
    rec.build("native/coincident", dup, 2);
    rec.build("native/coincident brute force", dup, 2, INFINITY, 3, true);
    std::vector<double> rect = {-1, -0.5, 0, 1, -0.5, 0, 1, 0.5, 0, -1, 0.5, 0};
    const auto shell = random_points(16, 0x99ull, 2.0);
    rect.insert(rect.end(), shell.begin(), shell.end());
    rec.build("native/exact rectangle", rect, 2);
    rec.build("native/grid 5^3", grid(5), 1);
    rec.build("native/grid 5^3", grid(5), 2);
    rec.build("native/grid 4^3", grid(4), 1);
  }
  {
    const auto pts = kfold_bundled_sphere::points();
    for (int k = 1; k <= 5; ++k) {
      rec.build("native/bundled sphere", pts, k, 0.25, 2);
      if (k >= 4) rec.build("native/bundled sphere brute force", pts, k, 0.25, 2, true);
    }
    rec.build("native/bundled sphere, fallback cap 50", pts, 4, 0.25, 2, false, 50);
    rec.build("native/bundled sphere, fallback cap 50", pts, 3, 0.25, 2, false, 50);
  }
  for (const int k : {1, 2, 3}) rec.build("native/checked = perturbed", random_points(22, 0x5eed0000ull + std::uint64_t(k)), k);
  for (const int k : {1, 3}) rec.build("native/reproducible", random_points(50, 0xbeefull), k);
  rec.build("native/thresholds", random_points(40, 0xdeadbeefull), 2);
  rec.build("native/thresholds", random_points(40, 0xdeadbeefull), 2, 0.2, 2);
  for (const auto& c : kfold_fixture().full) rec.build("native/rhomboidtiling " + c.name, c.points, c.k);
  for (const auto& c : kfold_fixture().summary) {
    rec.build("native/rhomboidtiling " + c.name, c.points, c.k);
    if (c.name.rfind("fcc512", 0) == 0 || c.name.rfind("hcp512", 0) == 0) {
      rec.build("native/fcc-hcp " + c.name, c.points, c.k, 4.0);
    }
  }
}

// Integer points of the sphere |p|^2 = r2 with (x, y, z) > 0 lexicographically
// (one of each antipodal pair).
std::vector<std::array<int, 3>> half_sphere(int r2) {
  std::vector<std::array<int, 3>> out;
  int r = 0;
  while (r * r <= r2) ++r;
  for (int x = -r; x <= r; ++x)
    for (int y = -r; y <= r; ++y)
      for (int z = -r; z <= r; ++z)
        if (x * x + y * y + z * z == r2 && std::array<int, 3>{x, y, z} > std::array<int, 3>{0, 0, 0})
          out.push_back({x, y, z});
  return out;
}

void k1_family(Recorder& rec) {
  // The clouds the K1 search found first (rust/tda-core/src/kfold/tests.rs
  // `clouds_beyond_the_exact_range_are_refused_up_front`; refused since #50).
  const std::vector<double> six = {1.9870000000000002e-159, 1.0, 7.0, -1.9870000000000002e-159, -1.0, -7.0,
                                   1.0, 2.087e-159, 7.0, -1.0, -2.087e-159, -7.0,
                                   -0.10273031149876855, -0.041859320309911796, -0.7901942646416045,
                                   0.10273031149876855, 0.041859320309911796, 0.7901942646416045};
  for (int k = 1; k <= 3; ++k) rec.build("k1/six points, 1e-159", six, k);
  const std::vector<double> six300 = {8.77e-300, 1.0, -7.0, -8.77e-300, -1.0, 7.0, 5.0, 1.277e-299, 5.0,
                                      -5.0, -1.277e-299, -5.0, -0.8371349063496085, -0.9712424658570333,
                                      0.16001201174060142, 0.8371349063496085, 0.9712424658570333,
                                      -0.16001201174060142};
  for (int k = 1; k <= 3; ++k) rec.build("k1/six points, 1e-300", six300, k);
  Rng r(8);
  const double eps[] = {1e-100, 1e-140, 1e-155, 1e-160, 1e-165, 1e-170, 1e-180, 1e-200, 1e-250, 1e-300};
  for (const int r2 : {25, 50, 75, 81, 125, 169}) {
    const auto half = half_sphere(r2);
    for (const double e : eps) {
      for (int trial = 0; trial < 3 * scale(); ++trial) {
        const int m = 3 + r.below(8);
        std::vector<int> chosen;
        while (int(chosen.size()) < std::min(m, int(half.size()))) {
          const int i = r.below(int(half.size()));
          if (std::find(chosen.begin(), chosen.end(), i) == chosen.end()) chosen.push_back(i);
        }
        std::sort(chosen.begin(), chosen.end());
        std::vector<double> c;
        for (std::size_t slot = 0; slot < chosen.size(); ++slot) {
          const auto& p = half[std::size_t(chosen[slot])];
          double q[3] = {double(p[0]), double(p[1]), double(p[2])};
          int zeros[3], nz = 0;
          for (int d = 0; d < 3; ++d)
            if (p[d] == 0) zeros[nz++] = d;
          if (nz == 0) continue;
          q[zeros[r.below(nz)]] = e * (1.0 + double(slot) + 0.37 * trial);
          c.insert(c.end(), {q[0], q[1], q[2], -q[0], -q[1], -q[2]});
        }
        const int inner = r.below(3);
        for (int i = 0; i < inner; ++i) {
          const double q[3] = {2 * r.uniform() - 1, 2 * r.uniform() - 1, 2 * r.uniform() - 1};
          c.insert(c.end(), {q[0], q[1], q[2], -q[0], -q[1], -q[2]});
        }
        const int n = int(c.size() / 3);
        for (int k = 1; k <= 4 && k <= n - 3; ++k) rec.build("k1/perturbed integer sphere", c, k);
      }
    }
  }
}

// The range check of #50 (exact.rs `check_exact_range`, after the centring)
// and the scaled orientation of the exact enumeration.
void range_family(Recorder& rec) {
  const std::vector<double> k1b = {
      -5.0, -5.0, -3.6427936448805807e-90, 5.0, 5.0, 3.6427936448805807e-90, -1.852515229899645e-118, 5.0, 5.0,
      1.852515229899645e-118, -5.0, -5.0, 1.5183935075412306e-128, 5.0, 5.0, -1.5183935075412306e-128, -5.0, -5.0,
      -7.0, 4.445953979611879e-143, -1.0, 7.0, -4.445953979611879e-143, 1.0, -7.0, 1.9118137786985255e-126, -1.0,
      7.0, -1.9118137786985255e-126, 1.0};
  for (int k = 1; k <= 3; ++k) rec.build("range/K1b cloud", k1b, k);
  const auto sp = sphere(20, 37, 59);
  for (const int e : {400, 900, -300, -900}) {
    std::vector<double> s = sp;
    for (auto& x : s) x = std::ldexp(x, e);
    for (int k = 2; k <= 3; ++k) rec.build("range/near-sphere times 2^" + std::to_string(e), s, k);
  }
  // A unit cloud plus one coordinate at 2^-l (as the centred coordinates see
  // it: an antipodal pair keeps the centre at 0): accepted down to l = 176,
  // refused below (the largest centred coordinate is in [2, 4), so the bound
  // is 2^(1 - 177)).
  Rng r(9);
  const auto u = uniform(r, 12, 4.0);
  for (const int l : {170, 175, 176, 180, 600}) {
    std::vector<double> c;
    for (std::size_t i = 0; i < u.size(); i += 3) c.insert(c.end(), {u[i] - 2, u[i + 1] - 2, u[i + 2] - 2, 2 - u[i], 2 - u[i + 1], 2 - u[i + 2]});
    c.insert(c.end(), {std::ldexp(1.0, -l), 0.5, 0.25, -std::ldexp(1.0, -l), -0.5, -0.25});
    rec.build("range/finest bit 2^-" + std::to_string(l), c, 2);
  }
  std::vector<double> huge = u;
  huge[0] = std::ldexp(1.5, 1023);  // centred: about 2^1022.5
  rec.build("range/coordinate 1.5 * 2^1023", huge, 1);
}

}  // namespace

int main() {
  std::printf("# The C++ k-fold builder's outcomes (test/native/kfold_cover.hpp), written by\n");
  std::printf("# test/native/record_kfold_fixture.cpp at TDA_RECORD_SCALE=%d; replayed by\n", scale());
  std::printf("# rust/tda-core/tests/kfold_cpp_builder.rs. Do not edit: re-record from the C++.\n");
  Recorder rec;
  differential(rec);
  native_suite(rec);
  k1_family(rec);
  range_family(rec);
  std::fprintf(stderr, "%zu clouds, %zu builds, %zu refusals, %zu simplices\n", rec.ids.size(), rec.builds,
               rec.refusals, rec.simplices);
  return 0;
}
