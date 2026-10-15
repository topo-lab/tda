// The weighted alpha and Delaunay–Čech builders, natively: the C++ that the
// module ran until 2026-10-15 (test/native/alpha_complex.hpp and
// delaunay_cech.hpp, with the C++ power sphere and Čech value rule; the Rust
// triangulation through its C ABI, as then) against the Rust port
// (rust/tda-core/src/alpha, through the probes of rust/tda-core-c), from the
// points to the ordered filtration (the reducer is the same Rust code on
// both paths in the module and is left out here; bench_wasm.mjs times the
// public API end to end).
//
//   bench check          compare the two outputs on every input (bits)
//   bench time <rounds>  alternate the two, median per input, after the check
//
// Single thread. Built by run.sh with -O3 -ffp-contract=off (the module's
// arithmetic has no FMA).
#include "../../test/native/alpha_complex.hpp"
#include "../../test/native/delaunay_cech.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

extern "C" {
struct TdaProbeBulk {
  std::int32_t dimension;
  const std::uint32_t* simplices[4];
  std::size_t simplices_len[4];
  const double* values[4];
  std::size_t values_len[4];
  const std::uint32_t* facets[4];
  std::size_t facets_len[4];
  std::uint32_t base[5];
  const std::uint32_t* order;
  std::size_t order_len;
  const std::uint32_t* rank;
  std::size_t rank_len;
  std::size_t repairs;
  std::size_t merged_points;
  char* error;
  std::size_t error_len;
  std::uint32_t status;
  void* owner;
};
TdaProbeBulk tda_probe_alpha(const double* coords, std::size_t len, double max_value);
TdaProbeBulk tda_probe_delaunay_cech(const double* points, std::size_t len, std::uint32_t dim, double max_radius,
                                     std::int32_t max_simplex_dimension);
void tda_probe_bulk_free(TdaProbeBulk* probe);
}

namespace {

struct Rng {
  std::uint64_t s;
  explicit Rng(std::uint64_t seed) : s(seed) {}
  double operator()() {
    std::uint64_t z = (s += 0x9e3779b97f4a7c15ull);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return double((z ^ (z >> 31)) >> 11) / 9007199254740992.0;
  }
};

struct Input {
  std::string name;
  bool alpha;
  int dim;  // Delaunay–Čech: point dimension
  std::vector<double> data;
  int calls;  // builds per timed sample (small inputs repeat)
};

std::vector<Input> inputs() {
  std::vector<Input> in;
  const auto uniform = [](std::size_t n, int d, std::uint64_t seed, double wmax) {
    Rng u(seed);
    std::vector<double> c;
    for (std::size_t i = 0; i < n; ++i) {
      for (int k = 0; k < d; ++k) c.push_back(u());
      if (wmax >= 0) c.push_back(wmax * u());
    }
    return c;
  };
  for (const std::size_t n : {100u, 1000u, 10000u, 50000u}) {
    in.push_back({"alpha uniform " + std::to_string(n), true, 3, uniform(n, 3, 11 + n, 0), n <= 100 ? 200 : n <= 1000 ? 20 : 1});
  }
  in.push_back({"alpha weighted 10000 (w <= 1e-3)", true, 3, uniform(10000, 3, 12, 1e-3), 1});
  {
    std::vector<double> g;
    for (int x = 0; x < 20; ++x)
      for (int y = 0; y < 20; ++y)
        for (int z = 0; z < 20; ++z) g.insert(g.end(), {double(x), double(y), double(z), 0.0});
    in.push_back({"alpha grid 20^3", true, 3, g, 1});
  }
  {
    Rng u(13);
    std::vector<double> p;
    const double o[3] = {0.3, -0.2, 0.5}, a[3] = {0.6, 0.48, 0}, b[3] = {-0.36, 0.48, 0.8};
    for (int i = 0; i < 20000; ++i) {
      const double s = u(), t = u();
      for (int d = 0; d < 3; ++d) p.push_back(o[d] + s * a[d] + t * b[d]);
      p.push_back(0.0);
    }
    in.push_back({"alpha coplanar 20000", true, 3, p, 1});
  }
  in.push_back({"dcech 1D 100000", false, 1, uniform(100000, 1, 21, -1), 1});
  in.push_back({"dcech 2D 50000", false, 2, uniform(50000, 2, 22, -1), 1});
  in.push_back({"dcech 3D 100", false, 3, uniform(100, 3, 23, -1), 200});
  in.push_back({"dcech 3D 10000", false, 3, uniform(10000, 3, 24, -1), 1});
  in.push_back({"dcech 3D 50000", false, 3, uniform(50000, 3, 25, -1), 1});
  return in;
}

const double kInf = std::numeric_limits<double>::infinity();

/// The C++ path; returns a checksum-free result for the comparison.
struct Cpp {
  tdageom::AlphaFiltration f;
  tdageom::AlphaFiltrationOrder o;
};

Cpp run_cpp(const Input& x) {
  Cpp r;
  if (x.alpha) {
    r.f = tdageom::weighted_alpha_filtration_3d(x.data);
    r.o = tdageom::filtration_order(r.f, kInf);
  } else {
    r.f = tdageom::delaunay_cech_filtration(x.data, x.dim).filtration;
    r.o = tdageom::delaunay_cech_order(r.f, kInf, 3);
  }
  return r;
}

TdaProbeBulk run_rust(const Input& x) {
  return x.alpha ? tda_probe_alpha(x.data.data(), x.data.size(), kInf)
                 : tda_probe_delaunay_cech(x.data.data(), x.data.size(), std::uint32_t(x.dim), kInf, 3);
}

bool same(const Cpp& c, const TdaProbeBulk& r) {
  if (r.status != 0 || r.dimension != c.f.dimension) return false;
  for (int d = 0; d < 4; ++d) {
    if (r.simplices_len[d] != c.f.simplices[d].size() || r.values_len[d] != c.f.values[d].size() ||
        r.facets_len[d] != c.f.facets[d].size())
      return false;
    for (std::size_t k = 0; k < c.f.simplices[d].size(); ++k)
      if (r.simplices[d][k] != std::uint32_t(c.f.simplices[d][k])) return false;
    if (!c.f.values[d].empty() && std::memcmp(r.values[d], c.f.values[d].data(), 8 * c.f.values[d].size()) != 0)
      return false;
    if (!c.f.facets[d].empty() && std::memcmp(r.facets[d], c.f.facets[d].data(), 4 * c.f.facets[d].size()) != 0)
      return false;
  }
  return r.order_len == c.o.order.size() && std::equal(c.o.order.begin(), c.o.order.end(), r.order) &&
         r.rank_len == c.o.rank.size() && std::equal(c.o.rank.begin(), c.o.rank.end(), r.rank);
}

double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "check";
  if (mode == "instr") {
    // bench instr <cpp|rust|none> <input index> <calls>: builds input <index>
    // and runs one side <calls> times, for counting instructions retired per
    // process (/usr/bin/time -l); "none" is the baseline (input only).
    const std::string side = argc > 2 ? argv[2] : "none";
    const std::size_t which = argc > 3 ? std::size_t(std::atoi(argv[3])) : 0;
    const int calls = argc > 4 ? std::atoi(argv[4]) : 1;
    const std::vector<Input> all = inputs();
    if (which >= all.size()) return 2;
    const Input& x = all[which];
    std::size_t sink = 0;
    for (int k = 0; k < calls; ++k) {
      if (side == "cpp") {
        sink += run_cpp(x).o.order.size();
      } else if (side == "rust") {
        TdaProbeBulk r = run_rust(x);
        sink += r.order_len;
        tda_probe_bulk_free(&r);
      }
    }
    std::printf("%s %s %zu\n", x.name.c_str(), side.c_str(), sink);
    return 0;
  }
  const int rounds = argc > 2 ? std::atoi(argv[2]) : 11;
  int bad = 0;
  for (const Input& x : inputs()) {
    const Cpp c = run_cpp(x);
    TdaProbeBulk r = run_rust(x);
    const bool ok = same(c, r);
    std::size_t simplices = 0;
    for (int d = 0; d < 4; ++d) simplices += c.f.values[d].size();
    tda_probe_bulk_free(&r);
    if (!ok) {
      ++bad;
      std::printf("DIFFERENT %s\n", x.name.c_str());
      continue;
    }
    if (mode != "time") {
      std::printf("equal %s (%zu simplices)\n", x.name.c_str(), simplices);
      continue;
    }
    std::vector<double> tc, tr;
    for (int k = 0; k < rounds; ++k) {
      for (int side = 0; side < 2; ++side) {
        const bool cpp_first = (k % 2 == 0);
        const bool do_cpp = (side == 0) == cpp_first;
        const double t0 = now();
        for (int call = 0; call < x.calls; ++call) {
          if (do_cpp) {
            const Cpp again = run_cpp(x);
            if (again.o.order.empty()) std::abort();
          } else {
            TdaProbeBulk again = run_rust(x);
            if (again.status != 0) std::abort();
            tda_probe_bulk_free(&again);
          }
        }
        (do_cpp ? tc : tr).push_back((now() - t0) / x.calls);
      }
    }
    std::sort(tc.begin(), tc.end());
    std::sort(tr.begin(), tr.end());
    const double mc = tc[tc.size() / 2], mr = tr[tr.size() / 2];
    std::printf("{\"input\":\"%s\",\"simplices\":%zu,\"cpp_ms\":%.4f,\"rust_ms\":%.4f,\"rust_over_cpp\":%.3f,\"rounds\":%d}\n",
                x.name.c_str(), simplices, 1e3 * mc, 1e3 * mr, mr / mc, rounds);
  }
  return bad == 0 ? 0 : 1;
}
