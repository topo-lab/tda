// Native differential test: the Rust port of the representations
// (rust/tda-core/src/representations, through the C ABI of rust/tda-core-c)
// against the C++ it replaced (test/native/representations_reference.hpp:
// the landscape kernel of src/geom/landscape.hpp and the image loop of
// persistenceImageFlat at 0657e6e6), in one native process,
// every output value compared bit for bit. See README.md.
//
//   cargo build --manifest-path rust/Cargo.toml -p tda-core-c --release --locked
//   clang++ -std=c++20 -O2 -ffp-contract=off benchmarks/rust_representations/differential.cpp \
//     rust/target/release/libtda_core_c.a -o differential && ./differential [cases] [seed]
//
// Both sides call the same exp and pow (the C library's), as they do in the
// module (scripts/build_ph.sh links emscripten's libm for both), so what is
// compared is the arithmetic each side does around them: the order of the
// image's sums, the pixel centres, the tents, the order statistics.
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

#include "../../test/native/representations_reference.hpp"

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
TdaResult tda_landscape(const double* pairs, std::size_t len, std::uint32_t first, std::uint32_t last,
                        const double* grid, std::size_t g);
TdaResult tda_image(const double* pairs, std::size_t len, std::uint32_t rows, std::uint32_t cols,
                    std::uint32_t auto_bounds, double birth_min, double birth_max, double pers_min,
                    double pers_max, double sigma, double weight_power);
}

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

struct Rng {
  std::uint64_t s;
  std::uint64_t next() {
    s += 0x9E3779B97F4A7C15ull;
    std::uint64_t z = s;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
  }
  double unit() { return double(next() >> 11) / 9007199254740992.0; }
  std::size_t below(std::size_t n) { return std::size_t(next() % n); }
};

std::uint64_t bits(double x) {
  std::uint64_t u;
  std::memcpy(&u, &x, 8);
  return u;
}

/// A value of one of several kinds: plain, on a tie grid, signed zero, huge, tiny.
double value(Rng& r, int style) {
  switch (style) {
    case 0: return r.unit() * 1.2 - 0.1;
    case 1: return double(r.below(17)) / 16.0;
    case 2: return r.below(2) ? -0.0 : 0.0;
    case 3: return (r.unit() * 2 - 1) * 1e300;
    case 4: return (r.unit() * 2 - 1) * 1e-300;
    default: return (r.unit() * 2 - 1) * 1e3;
  }
}

/// n pairs [birth, death, ...]: finite births, deaths >= births or +inf, some of length zero.
std::vector<double> pairs_of(Rng& r, std::size_t n) {
  const int style = int(r.below(6));
  std::vector<double> bd;
  for (std::size_t j = 0; j < n; ++j) {
    const double b = r.below(10) == 0 ? value(r, int(r.below(6))) : value(r, style);
    double d;
    switch (r.below(12)) {
      case 0: d = kInf; break;
      case 1: d = b; break;
      default: {
        const double e = value(r, style);
        d = e >= b ? e : b + (b - e);
        if (std::isnan(d) || d < b) d = kInf;
      }
    }
    bd.push_back(b);
    bd.push_back(d);
  }
  return bd;
}

struct Out {
  std::vector<double> values;
  bool ok = false;
};

Out take(TdaResult r) {
  Out o;
  o.ok = r.status == 0;
  if (o.ok && r.len) o.values.assign(r.data, r.data + r.len);
  tda_result_free(&r);
  return o;
}

struct Tally {
  std::uint64_t cases = 0, values = 0, mismatches = 0, nan_values = 0, refused = 0;  // refused: by Rust
};

void report(const char* name, const Tally& t, bool last) {
  std::printf("  \"%s\": {\"cases\": %" PRIu64 ", \"values\": %" PRIu64 ", \"mismatches\": %" PRIu64
              ", \"nan_values\": %" PRIu64 ", \"refused_by_rust\": %" PRIu64 "}%s\n",
              name, t.cases, t.values, t.mismatches, t.nan_values, t.refused, last ? "" : ",");
}

}  // namespace

int main(int argc, char** argv) {
  const std::uint64_t cases = argc > 1 ? std::strtoull(argv[1], nullptr, 10) : 100000;
  const std::uint64_t seed = argc > 2 ? std::strtoull(argv[2], nullptr, 0) : 0x7e9a11ull;
  Rng r{seed};
  Tally land, img;
  std::uint64_t printed = 0;
  for (std::uint64_t c = 0; c < cases; ++c) {
    // ---- landscape: levels first..last at once, against the kernel level by level.
    {
      const std::size_t n = r.below(8) == 0 ? r.below(400) : r.below(40);
      const std::vector<double> bd = pairs_of(r, n);
      std::size_t g = r.below(6) == 0 ? r.below(300) : r.below(24);
      std::vector<double> grid(g);
      const int gs = int(r.below(6));
      for (auto& x : grid) x = r.below(4) == 0 ? bd.empty() ? 0.0 : bd[2 * r.below(n)] : value(r, gs);
      for (auto& x : grid) if (!std::isfinite(x)) x = 0.5;
      if (r.below(3) == 0) std::sort(grid.begin(), grid.end());
      const std::uint32_t first = 1 + std::uint32_t(r.below(r.below(4) == 0 ? 40 : 5));
      const std::uint32_t last = first + std::uint32_t(r.below(r.below(4) == 0 ? 30 : 4));
      const Out got = take(tda_landscape(bd.data(), bd.size(), first, last, grid.data(), g));
      ++land.cases;
      if (!got.ok) {
        ++land.mismatches;
        if (printed++ < 10) std::fprintf(stderr, "landscape case %" PRIu64 " refused\n", c);
      } else {
        std::vector<double> tents;
        for (std::size_t j = 0; j < n; ++j)
          if (bd[2 * j] < bd[2 * j + 1] && !std::isinf(bd[2 * j + 1])) tents.insert(tents.end(), {bd[2 * j], bd[2 * j + 1]});
        for (std::uint32_t k = first; k <= last; ++k) {
          const std::vector<double> want = tdageom::persistence_landscape(tents.data(), tents.size() / 2, k, grid.data(), g);
          for (std::size_t i = 0; i < g; ++i) {
            const double a = got.values[(k - first) * g + i];
            ++land.values;
            if (bits(a) != bits(want[i])) {
              ++land.mismatches;
              if (printed++ < 10) std::fprintf(stderr, "landscape case %" PRIu64 " level %u point %zu: %a != %a\n", c, k, i, a, want[i]);
            }
          }
        }
      }
    }
    // ---- image: explicit or 'auto' bounds (the C++ given the bounds the Rust used).
    {
      const std::size_t n = r.below(10) == 0 ? r.below(300) : r.below(30);
      std::vector<double> bd = pairs_of(r, n);
      const int rows = 1 + int(r.below(r.below(8) == 0 ? 65 : 9));
      const int cols = 1 + int(r.below(r.below(8) == 0 ? 65 : 9));
      const bool automatic = r.below(3) == 0;
      double b0 = value(r, int(r.below(6))), p0 = value(r, int(r.below(6)));
      double b1 = b0 + (r.below(2) ? r.unit() * 2 + 1e-9 : std::ldexp(1.0 + r.unit(), -int(r.below(60))));
      double p1 = p0 + (r.below(2) ? r.unit() * 2 + 1e-9 : std::ldexp(1.0 + r.unit(), -int(r.below(60))));
      if (!(b1 > b0)) b1 = b0 + std::fabs(b0) + 1;
      if (!(p1 > p0)) p1 = p0 + std::fabs(p0) + 1;
      static const double sigmas[] = {0.1, 0.05, 0.01, 1.0, 10.0, 1e-3, 1e-150, 1e-300, 5e-324, 1e150};
      const double sigma = r.below(2) ? sigmas[r.below(10)] : std::ldexp(1.0 + r.unit(), int(r.below(40)) - 30);
      static const double powers[] = {1.0, 0.0, 2.0, 0.5, -1.0, 3.0, 40.0, -40.0};
      const double wp = r.below(2) ? powers[r.below(8)] : r.unit() * 6 - 3;
      bool has_finite = false;
      for (std::size_t j = 0; j < n; ++j) has_finite = has_finite || !std::isinf(bd[2 * j + 1]);
      const bool use_auto = automatic && has_finite;
      const Out got = take(tda_image(bd.data(), bd.size(), std::uint32_t(rows), std::uint32_t(cols), use_auto ? 1 : 0,
                                     b0, b1, p0, p1, sigma, wp));
      ++img.cases;
      // Rust refuses what the API refuses (bounds not finite after 'auto' on
      // huge values, a sigma whose 2 sigma^2 is not finite is fine): the C++
      // entry point did not check those; the API's wrapper did.
      if (!got.ok) {
        ++img.refused;
        if (printed++ < 10)
          std::fprintf(stderr, "image case %" PRIu64 " refused by Rust: auto %d, bounds %a %a %a %a, sigma %a, power %a\n", c,
                       int(use_auto), b0, b1, p0, p1, sigma, wp);
        continue;
      }
      if (use_auto) {
        b0 = got.values[0];
        b1 = got.values[1];
        p0 = got.values[2];
        p1 = got.values[3];
      } else if (bits(got.values[0]) != bits(b0) || bits(got.values[1]) != bits(b1) || bits(got.values[2]) != bits(p0) ||
                 bits(got.values[3]) != bits(p1)) {
        ++img.mismatches;
      }
      const std::vector<double> want = tdageom::persistence_image(bd, rows, cols, b0, b1, p0, p1, sigma, wp);
      for (std::size_t i = 0; i < want.size(); ++i) {
        const double a = got.values[4 + i];
        ++img.values;
        if (std::isnan(want[i])) ++img.nan_values;
        if (bits(a) != bits(want[i])) {
          ++img.mismatches;
          if (printed++ < 10) std::fprintf(stderr, "image case %" PRIu64 " pixel %zu: %a != %a\n", c, i, a, want[i]);
        }
      }
    }
  }
  std::printf("{\n  \"seed\": %" PRIu64 ",\n", seed);
  report("landscape", land, false);
  report("image", img, true);
  std::printf("}\n");
  return land.mismatches + img.mismatches == 0 ? 0 : 1;
}
