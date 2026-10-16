// Records the pair half of the native differential of the Rust ellipsoid
// builder (benchmarks/rust_ellipsoid/differential.cpp, checkPairs) from the
// C++ oracle alone, so that the comparison outlives the C++ (on branch
// archive/cpp since 2026-10-16). The cloud half of that differential is
// already recorded (test/fixtures/ellipsoid_rust/engine.txt).
//
// Per case: two ellipsoids from random centres, rotations and semi-axis
// profiles in the differential's six categories (generic ratios up to 10;
// ratios up to 1e9; tiny minor axes 1e-4..1e-7; identical shapes, half with
// identical frames; near-coincident centres 1e-8..1e-15 apart, one in ten
// coincident; centres 1e6 apart with tolerance 1e-12 and 200 iterations),
// the very inputs of the differential's first cases (same seeds); the C++'s
// finalize_ellipsoid (shape, inverse, Cholesky factor of both) and
// ellipsoid_pair_birth (radius, both bounds, mu, iterations, converged), or
// its refusal. Inputs and outputs are written as IEEE-754 bit patterns, so
// the platform's cos, sin and pow that drew the inputs do not matter to the
// reader (rust/tda-core/tests/ellipsoid_pair_cpp_oracle.rs).
//
// Build and run (from the repository root, after
// `cargo build --release --locked --manifest-path rust/Cargo.toml -p tda-core-c`):
//   clang++ -std=c++17 -O1 -ffp-contract=off test/native/record_ellipsoid_pairs.cpp \
//     rust/target/release/libtda_core_c.a -o /tmp/record_ellipsoid_pairs
//   /tmp/record_ellipsoid_pairs 480 rust/tda-core/tests/fixtures/ellipsoid/cpp_pairs.txt
//
// As in the differential, the header's std::hypot is the libm crate's
// (musl's, which the Emscripten module linked), through the Rust probe.
#include <cmath>

extern "C" double tda_probe_libm_hypot(double x, double y);
namespace std {
inline double tdadiff_hypot(double x, double y) { return tda_probe_libm_hypot(x, y); }
}  // namespace std
#define hypot tdadiff_hypot
#include "ellipsoid_complex.hpp"
#undef hypot

#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <stdexcept>
#include <vector>

namespace {

// The differential's generator, verbatim.
struct Gen {
  std::mt19937_64 rng;
  explicit Gen(std::uint64_t seed) : rng(seed) {}
  double unit() { return std::uniform_real_distribution<double>(0.0, 1.0)(rng); }
  double range(double lo, double hi) { return lo + (hi - lo) * unit(); }
  int below(int n) { return static_cast<int>(rng() % static_cast<std::uint64_t>(n)); }
};

// The differential's rotation, verbatim.
void rotation(Gen& g, int dim, double* f) {
  if (dim == 2) {
    const double t = g.range(-3.2, 3.2), c = std::cos(t), s = std::sin(t);
    const double r[4] = {c, s, -s, c};
    std::memcpy(f, r, sizeof r);
    return;
  }
  const double a = g.range(-3.2, 3.2), b = g.range(-3.2, 3.2), c = g.range(-3.2, 3.2);
  const double ca = std::cos(a), sa = std::sin(a), cb = std::cos(b), sb = std::sin(b), cc = std::cos(c),
               sc = std::sin(c);
  const double r[9] = {ca * cb, ca * sb * sc - sa * cc, ca * sb * cc + sa * sc,
                       sa * cb, sa * sb * sc + ca * cc, sa * sb * cc - ca * sc,
                       -sb,     cb * sc,                cb * cc};
  std::memcpy(f, r, sizeof r);
}

void hex(std::FILE* f, const double* v, std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t b;
    std::memcpy(&b, &v[i], 8);
    std::fprintf(f, " %016" PRIx64, b);
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <pairs> <file>\n", argv[0]);
    return 2;
  }
  const std::uint64_t pairs = std::strtoull(argv[1], nullptr, 10);
  std::FILE* f = std::fopen(argv[2], "w");
  if (!f) return 2;
  std::fprintf(f, "tda-wasm ellipsoid pair oracle, format 1\n");
  std::fprintf(f, "# Recorded by test/native/record_ellipsoid_pairs.cpp (%" PRIu64 " pairs) from the C++ oracle\n", pairs);
  std::fprintf(f, "# test/native/ellipsoid_complex.hpp (finalize_ellipsoid, ellipsoid_pair_birth) with musl's hypot,\n");
  std::fprintf(f, "# clang++ -std=c++17 -O1 -ffp-contract=off, on 2026-10-16 at base commit 9bbbef70. The inputs are\n");
  std::fprintf(f, "# those of benchmarks/rust_ellipsoid/differential.cpp checkPairs for the same case numbers.\n");
  std::fprintf(f, "# Per case: `pair <case> <dim> <category> <tolerance bits> <max iterations>`, `in` (ca fa la cb fb lb as\n");
  std::fprintf(f, "# bits), then `ok` (shape, inverse, Cholesky of a then b, radius, lower, upper, mu as bits,\n");
  std::fprintf(f, "# iterations, converged) or `error <message>`. Never edit.\n");
  std::uint64_t ok = 0, refused = 0, unconverged = 0;
  for (std::uint64_t c = 0; c < pairs; ++c) {
    Gen g(0x51ed270b2761dd2bull ^ (c * 0xbf58476d1ce4e5b9ull));
    const int dim = 2 + static_cast<int>(c % 2), cat = static_cast<int>((c / 2) % 6);
    double ca[3], cb[3], fa[9], fb[9], la[3], lb[3];
    double tol = 1e-6;
    int iters = 64;
    rotation(g, dim, fa);
    rotation(g, dim, fb);
    for (int d = 0; d < dim; ++d) {
      ca[d] = g.range(-1, 1);
      cb[d] = g.range(-1, 1);
    }
    auto profile = [&](double* l, double q) {
      l[0] = 1.0;
      for (int d = 1; d < dim; ++d) l[d] = d == dim - 1 ? 1.0 / q : (g.below(2) ? 1.0 : 1.0 / g.range(1.0, q));
    };
    switch (cat) {
      case 0: profile(la, g.range(1, 10)); profile(lb, g.range(1, 10)); break;
      case 1: profile(la, std::pow(10.0, g.range(1, 9))); profile(lb, std::pow(10.0, g.range(1, 9))); break;
      case 2:
        for (int d = 0; d < dim; ++d) la[d] = lb[d] = d == 0 ? 1.0 : std::pow(10.0, -g.range(4, 7));
        break;
      case 3: {
        const double q = g.below(2) ? 1.0 : g.range(1, 5);
        profile(la, q);
        std::memcpy(lb, la, sizeof la);
        if (g.below(2)) std::memcpy(fb, fa, sizeof fa);
        break;
      }
      case 4:
        profile(la, g.range(1, 10));
        profile(lb, g.range(1, 10));
        for (int d = 0; d < dim; ++d) cb[d] = ca[d] + std::pow(10.0, -g.range(8, 15)) * g.range(-1, 1);
        if (g.below(10) == 0) std::memcpy(cb, ca, sizeof ca);
        break;
      default:
        profile(la, g.range(1, 10));
        profile(lb, g.range(1, 10));
        for (int d = 0; d < dim; ++d) cb[d] = ca[d] + 1e6 * g.range(-1, 1);
        tol = 1e-12;
        iters = 200;
        break;
    }
    std::uint64_t tb;
    std::memcpy(&tb, &tol, 8);
    std::fprintf(f, "pair %" PRIu64 " %d %d %016" PRIx64 " %d\nin", c, dim, cat, tb, iters);
    hex(f, ca, std::size_t(dim));
    hex(f, fa, std::size_t(dim * dim));
    hex(f, la, std::size_t(dim));
    hex(f, cb, std::size_t(dim));
    hex(f, fb, std::size_t(dim * dim));
    hex(f, lb, std::size_t(dim));
    std::fprintf(f, "\n");
    try {
      auto make = [&](const double* c0, const double* fr, const double* l) {
        tdageom::Ellipsoid e;
        e.dim = dim;
        e.center.assign(c0, c0 + dim);
        e.frame.assign(fr, fr + dim * dim);
        e.semi_axes.assign(l, l + dim);
        tdageom::finalize_ellipsoid(e);
        return e;
      };
      const auto ea = make(ca, fa, la), eb = make(cb, fb, lb);
      const auto p = tdageom::ellipsoid_pair_birth(ea, eb, tol, iters);
      std::fprintf(f, "ok");
      for (const auto* e : {&ea, &eb})
        for (const auto* m : {&e->shape, &e->inverse_shape, &e->shape_cholesky}) hex(f, m->data(), m->size());
      const double r[4] = {p.radius, p.radius_lower, p.radius_upper, p.mu};
      hex(f, r, 4);
      std::fprintf(f, " %d %d\n", p.iterations, p.converged ? 1 : 0);
      ++ok;
      if (!p.converged) ++unconverged;
    } catch (const std::runtime_error& e) {
      std::fprintf(f, "error %s\n", e.what());
      ++refused;
    }
  }
  std::fclose(f);
  std::printf("recorded %" PRIu64 " pairs (%" PRIu64 " solved, %" PRIu64 " unconverged, %" PRIu64 " refused)\n", pairs,
              ok, unconverged, refused);
  return 0;
}
