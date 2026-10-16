// Records rust/tda-core/tests/fixtures/cech_dcech/cpp_oracle.txt: what the C++
// oracles of test_cech.cpp, test_delaunay_cech.cpp and test_edge_cases.cpp
// compute, so that the checks those tests made outlive the C++ (main keeps
// Rust only; the C++ moves to the archive branch). Read by
// rust/tda-core/tests/cech_dcech_cpp_oracle.rs, which checks the shipped Rust
// (rust/tda-core/src/geometry and src/alpha/delaunay_cech.rs) against it.
//
// Sources: cech_complex.hpp, cech_reference.hpp (the frozen builder before
// the facet-reuse value rule), cech_fixture.hpp (CGAL-backed values, moved
// into the fixture as they are), spheres_nd.hpp, spheres.hpp,
// delaunay_cech.hpp (which triangulates with the Rust triangulation through
// regular_triangulation.hpp, as the module did).
//
// Build and run (from test/native, after `cargo build -p tda-core-c --release`):
//   clang++ -std=c++17 -O1 -ffp-contract=off record_cech_dcech.cpp \
//     ../../rust/target/release/libtda_core_c.a -o build/record_cech_dcech
//   build/record_cech_dcech > ../../rust/tda-core/tests/fixtures/cech_dcech/cpp_oracle.txt
//
// Every double is written as its IEEE-754 bits in hex. The seeded inputs use
// integer generators and + - * / and floor only (the Rust test regenerates
// them); inputs drawn from std::mt19937_64 (not reproducible outside libc++)
// are written out.
#include "cech_complex.hpp"
#include "cech_fixture.hpp"
#include "cech_reference.hpp"
#include "delaunay_cech.hpp"
#include "spheres.hpp"
#include "spheres_nd.hpp"

#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <map>
#include <random>
#include <string>
#include <vector>

namespace {

std::uint64_t bits(double x) {
  std::uint64_t u;
  std::memcpy(&u, &x, sizeof u);
  return u;
}

double from_bits(std::uint64_t u) {
  double x;
  std::memcpy(&x, &u, sizeof x);
  return x;
}

struct Fnv {
  std::uint64_t h = 0xcbf29ce484222325ull;
  void u64(std::uint64_t v) {
    for (int k = 0; k < 8; ++k) h = (h ^ ((v >> (8 * k)) & 0xff)) * 0x100000001b3ull;
  }
  void f64(double x) { u64(std::isnan(x) ? 0x7ff8000000000000ull : bits(x)); }
};

void print_points(const std::vector<double>& p) {
  std::printf("p");
  for (double x : p) std::printf(" %016" PRIx64, bits(x));
  std::printf("\n");
}

// ---- the seeded generators (mirrored in the Rust test) ----------------------

/// test_cech.cpp's Rng: xorshift64, signed, divided by INT64_MAX.
struct SignedXorshift {
  std::uint64_t s;
  explicit SignedXorshift(std::uint64_t seed) : s(seed) {}
  double next() {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return static_cast<double>(static_cast<std::int64_t>(s)) / static_cast<double>(INT64_MAX);
  }
};

/// test_cech.cpp's uniform(): xorshift64, top 53 bits.
struct Xorshift53 {
  std::uint64_t s;
  explicit Xorshift53(std::uint64_t seed) : s(seed) {}
  double next() {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return static_cast<double>(s >> 11) / 9007199254740992.0;
  }
};

/// splitmix64, top 53 bits (as benchmarks/alpha_dcech/record_cpp.cpp).
struct SplitMix {
  std::uint64_t s;
  explicit SplitMix(std::uint64_t seed) : s(seed) {}
  double next() {
    s += 0x9e3779b97f4a7c15ull;
    std::uint64_t z = s;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return static_cast<double>((z ^ (z >> 31)) >> 11) / 9007199254740992.0;
  }
};

std::vector<double> sm_cloud(int n, int dim, std::uint64_t seed, double scale = 1.0, double offset = 0.0) {
  SplitMix u(seed);
  std::vector<double> p(std::size_t(n) * std::size_t(dim));
  for (auto& x : p) x = offset + scale * u.next();
  return p;
}

/// The libc++ std::mt19937_64 clouds of test_delaunay_cech.cpp (written out).
std::vector<double> mt_cloud(int n, int dim, std::uint64_t seed, double scale = 1.0, double offset = 0.0) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0, 1);
  std::vector<double> p(std::size_t(n) * std::size_t(dim));
  for (auto& x : p) x = offset + scale * u(rng);
  return p;
}

// ---- 1. the enclosing ball ----------------------------------------------------

void meb_named(const char* name, const std::vector<double>& pts, int dim) {
  const tdageom::BallNd b = tdageom::min_enclosing_ball_nd(pts, dim);
  std::printf("meb %s %d\n", name, dim);
  print_points(pts);
  std::printf("ball");
  for (double c : b.center) std::printf(" %016" PRIx64, bits(c));
  std::printf(" %016" PRIx64 "\n", bits(b.r2));
}

void record_meb() {
  meb_named("regular_tetrahedron", {1, 1, 1, 1, -1, -1, -1, 1, -1, -1, -1, 1}, 3);
  meb_named("obtuse_triangle", {0, 0, 4, 0, 2, 0.1}, 2);
  {
    std::vector<double> pts;
    for (int i = 0; i < 4; ++i)
      for (int sign = -1; sign <= 1; sign += 2) {
        std::vector<double> p(4, 0.0);
        p[std::size_t(i)] = sign;
        pts.insert(pts.end(), p.begin(), p.end());
      }
    meb_named("cross_polytope_4d", pts, 4);
  }
  {
    SignedXorshift rng(777777777ull);
    for (int trial = 0; trial < 100; ++trial) {
      const int dim = 2 + trial % 4;
      const int n = 1 + trial % 9;
      std::vector<double> pts;
      for (int i = 0; i < n * dim; ++i) pts.push_back(rng.next());
      meb_named(("random_" + std::to_string(trial)).c_str(), pts, dim);
    }
  }
  {
    const double d = 1e-6;
    meb_named("two_close_points", {0, 0, d, 0}, 2);
  }
  {
    SignedXorshift rng(777777777ull);
    std::vector<double> pts;
    for (int i = 0; i < 20 * 3; ++i) pts.push_back(1e8 + rng.next() * 1e-3);
    meb_named("far_from_origin_cluster", pts, 3);
  }
  {
    std::vector<double> flat;
    for (int i = 0; i <= 10; ++i) flat.insert(flat.end(), {double(i), 0, 0});
    meb_named("many_collinear", flat, 3);
  }
  // The exact degeneracies of meb_small_is_the_generic_ball_bit_for_bit.
  for (int dim = 1; dim <= 3; ++dim)
    meb_named(("all_equal_" + std::to_string(dim)).c_str(), std::vector<double>(std::size_t(dim) * 5, 0.25), dim);
  meb_named("three_collinear_2d", {0, 0, 1, 0, 2, 0}, 2);
  meb_named("diagonal_3d", {0, 0, 0, 1, 1, 1, 2, 2, 2, 3, 3, 3}, 3);
  meb_named("cocircular_square_3d", {0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0}, 3);

  // The sweep of meb_small_is_the_generic_ball_bit_for_bit: one digest of
  // every center coordinate and r2 per dimension and point count (300 inputs
  // each, six kinds).
  Xorshift53 u(20261005ull);
  for (int dim = 1; dim <= 3; ++dim) {
    for (std::size_t n = 1; n <= 16; ++n) {
      Fnv h;
      for (int trial = 0; trial < 300; ++trial) {
        std::vector<double> pts(n * std::size_t(dim));
        const int kind = trial % 6;
        const double scale = kind == 4 ? 1e-9 : 1.0;
        const double offset = kind == 3 ? 1e6 : 0.0;
        for (std::size_t i = 0; i < n; ++i) {
          for (int d = 0; d < dim; ++d) {
            double x = u.next();
            if (kind == 1) x = std::floor(4 * x) / 4;
            pts[i * std::size_t(dim) + std::size_t(d)] = offset + scale * x;
          }
          if (kind == 2 && dim >= 2) {
            const std::size_t at = i * std::size_t(dim);
            pts[at + std::size_t(dim) - 1] = 0.5 * pts[at];
          }
          if (kind == 5 && i > 0 && u.next() < 0.4) {
            const std::size_t from = std::size_t(u.next() * double(i));
            for (int d = 0; d < dim; ++d)
              pts[i * std::size_t(dim) + std::size_t(d)] = pts[from * std::size_t(dim) + std::size_t(d)];
          }
        }
        const tdageom::BallNd b = tdageom::min_enclosing_ball_nd(pts, dim);
        double c[3];
        double r2;
        tdageom::min_enclosing_ball_small(pts.data(), n, dim, c, r2);
        bool same = bits(r2) == bits(b.r2);
        for (int d = 0; d < dim; ++d) same = same && bits(c[d]) == bits(b.center[std::size_t(d)]);
        if (!same) std::fprintf(stderr, "small and generic differ: dim %d n %zu trial %d\n", dim, n, trial);
        for (int d = 0; d < dim; ++d) h.f64(b.center[std::size_t(d)]);
        h.f64(b.r2);
      }
      std::printf("mebsweep %d %zu %016" PRIx64 "\n", dim, n, h.h);
    }
  }

  // The supports of meb_small_support_branches_bit_for_bit: one digest per
  // dimension and kind of the C++ generic detail_nd::ball_of_support.
  {
    Xorshift53 v(99ull);
    std::map<std::pair<int, int>, Fnv> digest;
    std::map<std::pair<int, int>, int> count;
    for (int trial = 0; trial < 20000; ++trial) {
      const int dim = 1 + trial % 3;
      const int cnt = 1 + (trial / 3) % (dim + 1);
      std::vector<double> pts(std::size_t(cnt * dim));
      const int kind = (trial / 12) % 5;
      for (auto& x : pts) x = v.next();
      const auto at = [&](int i, int d) -> double& { return pts[std::size_t(i * dim + d)]; };
      if (kind == 1 && cnt >= 2) {
        const int j = 1 + int(v.next() * (cnt - 1));
        for (int d = 0; d < dim; ++d) at(j, d) = at(0, d);
      }
      if (kind == 2 && cnt >= 3) {
        for (int i = 2; i < cnt; ++i) {
          const double t = v.next() * 3 - 1;
          for (int d = 0; d < dim; ++d) at(i, d) = at(0, d) + t * (at(1, d) - at(0, d));
        }
      }
      if (kind == 3 && cnt >= 4 && dim == 3) {
        for (int i = 3; i < cnt; ++i) {
          const double a = v.next(), b = v.next();
          for (int d = 0; d < 3; ++d) at(i, d) = at(0, d) + a * (at(1, d) - at(0, d)) + b * (at(2, d) - at(0, d));
        }
      }
      if (kind == 4 && cnt >= 3) {
        for (int i = 2; i < cnt; ++i) {
          const double t = v.next();
          for (int d = 0; d < dim; ++d) at(i, d) = at(0, d) + t * (at(1, d) - at(0, d)) + 1e-13 * v.next();
        }
      }
      std::vector<const double*> support(static_cast<std::size_t>(cnt));
      for (int i = 0; i < cnt; ++i) support[std::size_t(i)] = pts.data() + i * dim;
      const tdageom::BallNd want = tdageom::detail_nd::ball_of_support(support, dim);
      Fnv& h = digest[{dim, kind}];
      for (int d = 0; d < dim; ++d) h.f64(want.center[std::size_t(d)]);
      h.f64(want.r2);
      ++count[{dim, kind}];
    }
    for (const auto& kv : digest)
      std::printf("support %d %d %d %016" PRIx64 "\n", kv.first.first, kv.first.second,
                  count[kv.first], kv.second.h);
  }

  // circumsphere_nd_degenerate_support_falls_back: the dependent support
  // {0,0}, {2,0}, {1,0}, through the C++ circumsphere and ball_of_support.
  {
    const std::vector<double> pts = {0, 0, 2, 0, 1, 0};
    std::vector<const double*> support = {pts.data(), pts.data() + 2, pts.data() + 4};
    const tdageom::BallNd c = tdageom::detail_nd::circumsphere(support, 2);
    const tdageom::BallNd b = tdageom::detail_nd::ball_of_support(support, 2);
    std::printf("supportball collinear_triple 2\n");
    print_points(pts);
    std::printf("circumsphere %016" PRIx64 " %016" PRIx64 " %016" PRIx64 "\n", bits(c.center[0]),
                bits(c.center[1]), bits(c.r2));
    std::printf("ball %016" PRIx64 " %016" PRIx64 " %016" PRIx64 "\n", bits(b.center[0]),
                bits(b.center[1]), bits(b.r2));
  }
}

// ---- 2. the power sphere (test_edge_cases.cpp) -------------------------------

void power_named(const char* name, const std::vector<tdageom::WeightedPoint>& wps) {
  const tdageom::Ball s = tdageom::power_sphere(wps);
  std::printf("power %s %zu\n", name, wps.size());
  std::printf("p");
  for (const auto& w : wps)
    std::printf(" %016" PRIx64 " %016" PRIx64 " %016" PRIx64 " %016" PRIx64, bits(w.p[0]), bits(w.p[1]),
                bits(w.p[2]), bits(w.w));
  std::printf("\n");
  std::printf("sphere %016" PRIx64 " %016" PRIx64 " %016" PRIx64 " %016" PRIx64 "\n", bits(s.center[0]),
              bits(s.center[1]), bits(s.center[2]), bits(s.r2));
}

void record_power() {
  power_named("collinear_triple", {{{0, 0, 0}, 0.0}, {{2, 0, 0}, 0.0}, {{1, 0, 0}, 0.0}});
  power_named("three_copies", {{{1, 1, 1}, 0.1}, {{1, 1, 1}, 0.1}, {{1, 1, 1}, 0.1}});
  power_named("coplanar_four", {{{0, 0, 0}, 0}, {{2, 0, 0}, 0}, {{0, 2, 0}, 0}, {{2, 2, 0}, 0}});
}

// ---- 3. the full Čech complex ---------------------------------------------------

using Key = std::vector<int>;

template <class S>
std::map<Key, double> as_map(const std::vector<S>& list) {
  std::map<Key, double> m;
  for (const auto& s : list) {
    Key k = s.vertices;
    std::sort(k.begin(), k.end());
    m[k] = s.filtration;
  }
  return m;
}

void print_key(const Key& k) {
  for (std::size_t i = 0; i < k.size(); ++i) std::printf("%s%d", i ? "," : "", k[i]);
}

/// A full Čech complex (cech_complex.hpp), simplices with sorted vertices in
/// lexicographic (std::map) order. `full`: every simplex with its value bits
/// (and, with `reference`, the bits of cech_reference.hpp, the frozen builder
/// before the facet-reuse value rule). Otherwise the count and one digest of
/// every simplex and value bit, and with `reference` the digest of the frozen
/// builder's complex and the simplices whose frozen value differs from the
/// current one ("moved", as a difference of bits).
void cech_case(const std::string& name, const std::vector<double>& pts, int dim, double r, int k,
               std::size_t budget, bool reference, bool full) {
  std::printf("cech %s %d %016" PRIx64 " %d %zu %d\n", name.c_str(), dim, bits(r), k,
              budget == std::numeric_limits<std::size_t>::max() ? std::size_t(0) : budget, reference ? 1 : 0);
  print_points(pts);
  try {
    const auto now = as_map(tdageom::cech_complex(pts, dim, r, k, budget));
    std::map<Key, double> before;
    if (reference) before = as_map(cech_reference::cech_complex(pts, dim, r, k));
    if (reference && before.size() != now.size()) std::fprintf(stderr, "%s: reference has another simplex set\n", name.c_str());
    if (full) {
      for (const auto& kv : now) {
        std::printf("s ");
        print_key(kv.first);
        std::printf(" %016" PRIx64, bits(kv.second));
        if (reference) std::printf(" %016" PRIx64, bits(before.at(kv.first)));
        std::printf("\n");
      }
    } else {
      Fnv h;
      for (const auto& kv : now) {
        h.u64(kv.first.size());
        for (int v : kv.first) h.u64(std::uint64_t(v));
        h.f64(kv.second);
      }
      std::printf("digest %zu %016" PRIx64 "\n", now.size(), h.h);
      if (reference) {
        Fnv g;
        for (const auto& kv : before) {
          g.u64(kv.first.size());
          for (int v : kv.first) g.u64(std::uint64_t(v));
          g.f64(kv.second);
        }
        std::printf("refdigest %016" PRIx64 "\n", g.h);
      }
      for (const auto& kv : now) {
        if (!reference || bits(before.at(kv.first)) == bits(kv.second)) continue;
        // The frozen value as the difference of its bits from the current
        // value's (both positive and finite here, so the difference counts ulps).
        std::printf("moved ");
        print_key(kv.first);
        std::printf(" %" PRId64 "\n", std::int64_t(bits(before.at(kv.first)) - bits(kv.second)));
      }
    }
  } catch (const std::exception& e) {
    std::printf("err %s\n", e.what());
  }
  std::printf("end\n");
}

void record_cech() {
  const std::size_t none = std::numeric_limits<std::size_t>::max();
  // cech_filtration_monotone_and_bounded.
  {
    SignedXorshift rng(777777777ull);
    std::vector<double> pts;
    for (int i = 0; i < 18 * 3; ++i) pts.push_back(rng.next() * 2);
    cech_case("monotone_18_3d", pts, 3, 0.9, 3, none, false, true);
  }
  // cech_simplex_budget_throws and full_cech_messages_and_budget_are_unchanged.
  {
    SignedXorshift rng(777777777ull);
    std::vector<double> pts;
    for (int i = 0; i < 12 * 3; ++i) pts.push_back(rng.next() * 0.01);
    cech_case("budget_dense_12", pts, 3, 1.0, 4, 50, false, true);
    cech_case("budget_dense_mt_12", mt_cloud(12, 3, 4444, 0.01), 3, 1.0, 4, 50, false, true);
  }
  // cech_max_dim_zero_returns_vertices_only.
  cech_case("max_dim_zero", {0, 0, 0, 1, 0, 0}, 3, 1.0, 0, none, false, true);
  // full_cech_keeps_its_simplices_and_values_move_by_rounding_only: the
  // CGAL fixture's inputs and the mt19937 clouds, with the frozen builder.
  for (const auto& c : cech_fixture_cases())
    cech_case("cgal_input_" + c.name, c.points, c.dim, c.max_radius, c.max_simplex_dim, none, true, true);
  for (int dim = 2; dim <= 4; ++dim)
    for (std::uint64_t seed = 1; seed <= 4; ++seed)
      cech_case("rounding_d" + std::to_string(dim) + "_s" + std::to_string(seed),
                mt_cloud(dim == 4 ? 18 : 40, dim, 70 + 10 * dim + seed), dim, dim == 4 ? 0.6 : 0.3, dim, none, true, false);

  // cech_matches_cgal_oracle: the CGAL-backed values (cech_fixture.hpp, as
  // generated by gen_cech_fixture.mjs), moved here unchanged.
  for (const auto& c : cech_fixture_cases()) {
    std::printf("cgal %s %d %016" PRIx64 " %d\n", c.name.c_str(), c.dim, bits(c.max_radius), c.max_simplex_dim);
    print_points(c.points);
    for (std::size_t i = 0; i < c.simplices.size(); ++i) {
      std::printf("s ");
      print_key(c.simplices[i]);
      std::printf(" %016" PRIx64 "\n", bits(c.filtrations[i]));
    }
    std::printf("end\n");
  }
}

// ---- 4. the Delaunay–Čech filtration -------------------------------------------

std::string dc_digest(const tdageom::DelaunayCechFiltration& dc) {
  Fnv h;
  const auto& f = dc.filtration;
  h.u64(std::uint64_t(std::int64_t(f.dimension)));
  for (int d = 0; d < 4; ++d) {
    h.u64(f.simplices[d].size());
    for (int v : f.simplices[d]) h.u64(std::uint64_t(v));
    h.u64(f.facets[d].size());
    for (std::uint32_t x : f.facets[d]) h.u64(x);
    h.u64(f.values[d].size());
    for (double x : f.values[d]) h.f64(x);
  }
  h.u64(dc.repairs);
  h.u64(dc.merged_points);
  char buf[17];
  std::snprintf(buf, sizeof buf, "%016" PRIx64, h.h);
  return buf;
}

std::string input_digest(const std::vector<double>& p, int dim) {
  Fnv h;
  h.u64(std::uint64_t(dim));
  h.u64(p.size());
  for (double x : p) h.f64(x);
  char buf[17];
  std::snprintf(buf, sizeof buf, "%016" PRIx64, h.h);
  return buf;
}

void dc_case(const std::string& name, const std::vector<double>& pts, int dim) {
  std::printf("dc %s %d %s ", name.c_str(), dim, input_digest(pts, dim).c_str());
  try {
    const auto dc = tdageom::delaunay_cech_filtration(pts, dim);
    std::printf("ok %s %d %zu %zu\n", dc_digest(dc).c_str(), dc.filtration.dimension, dc.repairs,
                dc.merged_points);
  } catch (const std::exception& e) {
    std::printf("err %s\n", e.what());
  }
}

std::vector<double> with_copies_every(std::vector<double> p, int dim, int first, int step, int n) {
  for (int i = first; i < n; i += step)
    p.insert(p.end(), p.begin() + std::ptrdiff_t(i) * dim, p.begin() + std::ptrdiff_t(i + 1) * dim);
  return p;
}

/// The inputs of the Rust port of test_delaunay_cech.cpp
/// (delaunay_cech_inputs() in the Rust test): splitmix clouds of the C++
/// test's sizes and its exact lattices.
void record_dc() {
  for (std::uint64_t seed = 1; seed <= 6; ++seed) {
    dc_case("d1_2d_s" + std::to_string(seed), sm_cloud(150, 2, seed), 2);
    dc_case("d1_3d_s" + std::to_string(seed), sm_cloud(90, 3, 100 + seed), 3);
  }
  dc_case("d1_1d", sm_cloud(40, 1, 7), 1);
  dc_case("d1_3d_offset", sm_cloud(80, 3, 8, 1e-3, 1e6), 3);
  for (int dim = 2; dim <= 3; ++dim)
    for (int slant = 0; slant <= 1; ++slant) {
      SplitMix u(31 + std::uint64_t(dim) + 2 * std::uint64_t(slant));
      std::vector<double> pts;
      for (int i = 0; i < 25; ++i) {
        const double t = u.next();
        pts.push_back(t);
        pts.push_back(slant ? 0.3 * t - 0.2 : 0.0);
        if (dim == 3) pts.push_back(slant ? -0.7 * t + 0.1 : 0.0);
      }
      dc_case("line_" + std::to_string(dim) + "d_slant" + std::to_string(slant), pts, dim);
    }
  {
    SplitMix u(41);
    std::vector<double> pts;
    for (int i = 0; i < 60; ++i) {
      const double a = u.next(), b = u.next();
      pts.insert(pts.end(), {a, b, 0.3 * a - 0.2 * b + 0.5});
    }
    dc_case("tilted_plane", pts, 3);
  }
  {
    std::vector<double> pts;
    for (int i = 0; i < 7; ++i) pts.insert(pts.end(), {0.25, -3.0});
    dc_case("all_equal", pts, 2);
    dc_case("one_point", {1.0, 2.0, 3.0}, 3);
  }
  for (int dim = 1; dim <= 3; ++dim)
    for (std::uint64_t seed = 1; seed <= 5; ++seed) {
      const int n = dim == 1 ? 60 : dim == 2 ? 70 : 40;
      dc_case("d2_" + std::to_string(dim) + "d_s" + std::to_string(seed), sm_cloud(n, dim, 1000 * std::uint64_t(dim) + seed), dim);
    }
  {
    std::vector<double> g2, g3, bcc, dyadic;
    for (int i = 0; i < 7; ++i)
      for (int j = 0; j < 7; ++j) g2.insert(g2.end(), {double(i), double(j)});
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j)
        for (int l = 0; l < 4; ++l) g3.insert(g3.end(), {double(i), double(j), double(l)});
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        for (int l = 0; l < 3; ++l) {
          bcc.insert(bcc.end(), {double(i), double(j), double(l)});
          bcc.insert(bcc.end(), {i + 0.5, j + 0.5, l + 0.5});
        }
    for (int i = 0; i < 8; ++i)
      for (int j = 0; j < 8; ++j) dyadic.insert(dyadic.end(), {0.125 * i, 0.125 * j - 3});
    dc_case("grid_7x7", g2, 2);
    dc_case("grid_4cubed", g3, 3);
    dc_case("bcc_3", bcc, 3);
    dc_case("dyadic_8x8", dyadic, 2);
    dc_case("copies_40_10", with_copies_every(sm_cloud(40, 3, 77), 3, 0, 4, 40), 3);
  }
  for (int dim = 2; dim <= 3; ++dim) dc_case("d4_" + std::to_string(dim) + "d", sm_cloud(dim == 2 ? 120 : 60, dim, 500 + std::uint64_t(dim)), dim);
  for (int dim = 2; dim <= 3; ++dim)
    for (std::uint64_t seed = 1; seed <= 8; ++seed)
      dc_case("d5_" + std::to_string(dim) + "d_s" + std::to_string(seed), sm_cloud(dim == 2 ? 300 : 150, dim, 9000 + 10 * std::uint64_t(dim) + seed), dim);
  for (int dim = 1; dim <= 3; ++dim)
    dc_case("d7_copies_" + std::to_string(dim) + "d", with_copies_every(sm_cloud(30, dim, 600 + std::uint64_t(dim)), dim, 3, 4, 30), dim);
  for (std::uint64_t seed = 1; seed <= 4; ++seed)
    dc_case("d7_runaway_s" + std::to_string(seed), with_copies_every(sm_cloud(200, 3, 4200 + seed), 3, 0, 5, 200), 3);
  {
    std::vector<double> g2, g3, circle, sphere;
    for (int i = 0; i < 12; ++i)
      for (int j = 0; j < 12; ++j) g2.insert(g2.end(), {0.1 * i, 0.1 * j});
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j)
        for (int l = 0; l < 5; ++l) g3.insert(g3.end(), {double(i), double(j), double(l)});
    // 24 points on the unit circle by the rational parametrization (no
    // sin/cos: the same bits on every platform).
    for (int i = 0; i < 24; ++i) {
      const double t = (i - 12) / 6.0;
      circle.insert(circle.end(), {(1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)});
    }
    for (int i = 0; i < 8; ++i) sphere.insert(sphere.end(), {i & 1 ? 1.0 : -1.0, i & 2 ? 1.0 : -1.0, i & 4 ? 1.0 : -1.0});
    for (int a = -1; a <= 1; a += 2)
      for (int ax = 0; ax < 3; ++ax) {
        double p[3] = {0, 0, 0};
        p[ax] = a * std::sqrt(3.0);
        sphere.insert(sphere.end(), {p[0], p[1], p[2]});
      }
    dc_case("cospherical_grid_12x12", g2, 2);
    dc_case("cospherical_grid_5cubed", g3, 3);
    dc_case("cospherical_circle_24", circle, 2);
    dc_case("cospherical_sphere_14", sphere, 3);
  }
  for (const int k : {4, 9, 12}) {
    std::vector<double> g;
    for (int i = 0; i < k; ++i)
      for (int j = 0; j < k; ++j) g.insert(g.end(), {double(i), double(j)});
    dc_case("d8_grid_" + std::to_string(k), g, 2);
  }
  {
    std::vector<double> g;
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j)
        for (int l = 0; l < 5; ++l) g.insert(g.end(), {0.1 * i, 0.1 * j, 0.1 * l});
    dc_case("d8_tenth_5cubed", g, 3);
    dc_case("d8_copies_60_12", with_copies_every(sm_cloud(60, 3, 818), 3, 0, 1, 12), 3);
  }
  for (int dim = 2; dim <= 3; ++dim) {
    const auto base = sm_cloud(80, dim, 3300 + std::uint64_t(dim));
    dc_case("d9_" + std::to_string(dim) + "d_base", base, dim);
    const double tr[3][2] = {{1.0, 1e6}, {1e-6, 0.0}, {1e-3, -1e5}};
    for (int t = 0; t < 3; ++t) {
      std::vector<double> moved(base);
      for (auto& x : moved) x = tr[t][1] + tr[t][0] * x;
      dc_case("d9_" + std::to_string(dim) + "d_t" + std::to_string(t), moved, dim);
    }
  }
  // D10: the refusals, with their texts.
  const double nan = std::nan("");
  const double inf = std::numeric_limits<double>::infinity();
  dc_case("refuse_dim_4", {0, 0, 0, 0}, 4);
  dc_case("refuse_dim_0", {0, 0, 1, 1}, 0);
  dc_case("refuse_length", {0, 0, 1}, 2);
  dc_case("refuse_empty", {}, 2);
  dc_case("refuse_nan", {0, nan, 1, 1}, 2);
  dc_case("refuse_inf", {0, 0, inf, 1}, 2);
  for (const auto& [r, k] : std::vector<std::pair<double, int>>{{0.0, 2}, {-1.0, 2}, {nan, 2}, {1.0, -1}}) {
    std::printf("cutoff %016" PRIx64 " %d ", bits(r), k);
    try {
      tdageom::detail_dcech::validate_cutoff(r, k);
      std::printf("ok\n");
    } catch (const std::exception& e) {
      std::printf("err %s\n", e.what());
    }
  }
}

}  // namespace

int main() {
  std::printf("# Recorded by test/native/record_cech_dcech.cpp (2026-10-16, base commit 9bbbef70)\n");
  std::printf("# from the C++ oracles test/native/cech_complex.hpp, cech_reference.hpp, spheres_nd.hpp,\n");
  std::printf("# spheres.hpp, delaunay_cech.hpp (on the Rust triangulation via regular_triangulation.hpp),\n");
  std::printf("# and the CGAL-backed values of test/native/cech_fixture.hpp (gen_cech_fixture.mjs);\n");
  std::printf("# clang++ -std=c++17 -O1 -ffp-contract=off, Apple arm64. Doubles are IEEE-754 bits in hex.\n");
  std::printf("# Read by rust/tda-core/tests/cech_dcech_cpp_oracle.rs. Never edit; re-record deliberately.\n");
  (void)from_bits;
  record_meb();
  record_power();
  record_cech();
  record_dc();
  return 0;
}
