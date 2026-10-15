// The k-fold cover builder, native: the C++ builder the module ran until
// 2026-10-15 (test/native/kfold_cover.hpp, the oracle) against the Rust port
// (rust/tda-core/src/kfold through tda_kfold_probe), on the same inputs.
// Outputs are compared first (every mosaic id, simplex, value bit and
// diagnostic); then each case is timed in alternating rounds, and the median
// of each side is printed with the ratio Rust / C++.
//
//   build/bench [rounds]            (run.sh builds it)
//
// The Rust side's time includes packing its result into one array of
// doubles (the probe's output); the C++ side's, building its
// KFoldCoverComplex (a vector per simplex). Timings mean something only on a
// quiet machine (three one-minute load averages below 6).
#include "../../test/native/kfold_cover.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

extern "C" {
struct TdaResult {
  double* data;
  std::size_t len;
  std::size_t cap;
  char* error;
  std::size_t error_len;
  std::uint32_t status;
};
void tda_result_free(TdaResult* result);
TdaResult tda_kfold_probe(const double* coords, std::size_t len, std::int32_t k, double max_squared_radius,
                          std::int32_t max_simplex_dim, std::uint32_t brute_force, std::size_t exact_fallback_cap);
}

namespace {

struct Rng {
  std::uint64_t s;
  explicit Rng(std::uint64_t seed) : s(seed * 0x9e3779b97f4a7c15ull + 0x2545f4914f6cdd1dull) {}
  double uniform() {
    s ^= s >> 12;
    s ^= s << 25;
    s ^= s >> 27;
    return double((s * 0x2545f4914f6cdd1dull) >> 11) / 9007199254740992.0;
  }
};

std::vector<double> uniform(int n, std::uint64_t seed) {
  Rng r(seed);
  std::vector<double> p(std::size_t(3 * n));
  for (auto& x : p) x = r.uniform();
  return p;
}

std::vector<double> jittered_fcc(int side, double amp, std::uint64_t seed) {
  Rng r(seed);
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

std::vector<double> sphere(int m) {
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

std::vector<double> pack(const tdageom::KFoldCoverComplex& c, int k) {
  std::vector<double> out;
  const auto& d = c.diagnostics;
  out.push_back(double(c.mosaic_vertices.size()));
  out.push_back(double(k));
  for (const auto& v : c.mosaic_vertices)
    for (const int a : v) out.push_back(double(a));
  out.push_back(double(c.simplices.size()));
  std::size_t off = 0;
  out.push_back(0);
  for (const auto& s : c.simplices) {
    off += s.vertices.size();
    out.push_back(double(off));
  }
  for (const auto& s : c.simplices)
    for (const int v : s.vertices) out.push_back(double(v));
  for (const auto& s : c.simplices) out.push_back(s.filtration);
  out.push_back(double(d.num_mosaic_vertices));
  out.push_back(double(d.num_mosaic_cells));
  for (const std::size_t x : d.mosaic_cells_by_dim) out.push_back(double(x));
  for (const std::size_t x : {d.num_octahedra, d.num_top_rhomboids, d.clamped_cells, d.exact_sign_fallbacks,
                              d.interval_anomalies, d.hidden_level_vertices}) {
    out.push_back(double(x));
  }
  out.push_back(d.used_exact_fallback ? 1.0 : 0.0);
  out.push_back(double(d.duplicate_simplices));
  out.push_back(d.squared_radius_bound);
  out.push_back(double(d.num_points));
  return out;
}

double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

struct Case {
  std::string name;
  std::vector<double> coords;
  int k;
};

std::size_t rust_run(const Case& c, std::vector<double>* keep) {
  TdaResult r = tda_kfold_probe(c.coords.data(), c.coords.size(), c.k, INFINITY, 3, 0, 128);
  if (r.status != 0) {
    std::fprintf(stderr, "rust refused %s: %.*s\n", c.name.c_str(), int(r.error_len), r.error);
    std::exit(2);
  }
  const std::size_t len = r.len;
  if (keep) keep->assign(r.data, r.data + r.len);
  tda_result_free(&r);
  return len;
}

std::size_t cpp_run(const Case& c, std::vector<double>* keep) {
  const auto out = tdageom::kfold_cover_complex_3d(c.coords, c.k);
  if (keep) *keep = pack(out, c.k);
  return out.simplices.size();
}

double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

}  // namespace

int main(int argc, char** argv) {
  const int rounds = argc > 1 ? std::atoi(argv[1]) : 11;
  std::vector<Case> cases;
  for (const int n : {200, 1000}) {
    for (int k = 1; k <= 4; ++k) cases.push_back({"uniform " + std::to_string(n) + " k=" + std::to_string(k), uniform(n, 9000 + std::uint64_t(n)), k});
  }
  cases.push_back({"uniform 3000 k=2", uniform(3000, 12000), 2});
  cases.push_back({"uniform 100 k=8", uniform(100, 12100), 8});
  cases.push_back({"jittered fcc 8 (256) k=4", jittered_fcc(8, 1e-3, 77), 4});
  cases.push_back({"sphere 40 k=3 (exact fallback)", sphere(40), 3});

  // BENCH_LIST=1: print the case names. BENCH_ONLY=rust|cpp (and
  // BENCH_CASE=<name>): run one side of each (that) case once and exit, for
  // process counters such as `/usr/bin/time -l`'s instructions retired.
  if (std::getenv("BENCH_LIST")) {
    for (const Case& c : cases) std::printf("%s\n", c.name.c_str());
    return 0;
  }
  const char* only = std::getenv("BENCH_ONLY");
  const char* pick = std::getenv("BENCH_CASE");
  if (only) {
    for (const Case& c : cases) {
      if (pick && c.name != pick) continue;
      const std::size_t n = std::string(only) == "rust" ? rust_run(c, nullptr) : cpp_run(c, nullptr);
      std::printf("%s %s: %zu\n", only, c.name.c_str(), n);
    }
    return 0;
  }
  std::printf("%-34s %10s %12s %12s %8s\n", "case", "simplices", "C++ ms", "Rust ms", "Rust/C++");
  for (const Case& c : cases) {
    std::vector<double> a, b;
    rust_run(c, &a);
    const std::size_t count = cpp_run(c, &b);
    bool same = a.size() == b.size();
    for (std::size_t i = 0; same && i < a.size(); ++i) same = std::memcmp(&a[i], &b[i], sizeof(double)) == 0;
    if (!same) {
      std::printf("%-34s OUTPUTS DIFFER\n", c.name.c_str());
      return 1;
    }
    std::vector<double> tc, tr;
    for (int r = 0; r < rounds; ++r) {
      // Alternate which side goes first.
      for (int side = 0; side < 2; ++side) {
        const bool rust = (side == 0) == (r % 2 == 0);
        const double t0 = now();
        volatile std::size_t sink = rust ? rust_run(c, nullptr) : cpp_run(c, nullptr);
        (void)sink;
        (rust ? tr : tc).push_back(1e3 * (now() - t0));
      }
    }
    const double mc = median(tc), mr = median(tr);
    std::printf("%-34s %10zu %12.2f %12.2f %8.3f\n", c.name.c_str(), count, mc, mr, mr / mc);
  }
  return 0;
}
