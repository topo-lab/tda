// Records rust/tda-core/tests/fixtures/representations_cpp/cases.txt: what the
// C++ landscape kernel and image loop (representations_reference.hpp: the
// kernel of src/geom/landscape.hpp and the loop of persistenceImageFlat at
// 0657e6e6) compute on the kinds of input of the native differential
// benchmarks/rust_representations/differential.cpp (pairs plain, on a tie
// grid, signed zeros, +-1e300, +-1e-300 and +-1e3; essential and zero-length
// pairs; grids sorted or not, on the pairs' own ends; 1 to 69 levels; images
// of 1x1 to 65x65 pixels, sigma from 5e-324 to 1e150 or 2^-30..2^10, weight
// powers -40 to 40), so that the comparison outlives the C++. Checked by
// rust/tda-core/tests/representations_cpp_oracle.rs, which regenerates the
// same inputs (the generator below is mirrored there statement for
// statement: integer splitmix64, + - * / and exact powers of two only).
//
// Compiled with Emscripten, so that exp and pow are musl's, as they were in
// the module the C++ ran in (the Rust calls musl-math, the port of the same
// routines, on every target):
//
//   source ~/emsdk/emsdk_env.sh
//   em++ -std=c++17 -O2 -ffp-contract=off -sENVIRONMENT=node \
//     test/native/record_representations_fixture.cpp -o /tmp/record_repr.js
//   node /tmp/record_repr.js 4000 > rust/tda-core/tests/fixtures/representations_cpp/cases.txt
//
// Per case one line: `L` (landscape) or `I` (image), the case number, the
// digest of the input, the number of output values, the number of NaN values
// and the digest of the output (every value's bits, NaN folded to one
// pattern: wasm leaves a NaN's sign to the host).
#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

#include "representations_reference.hpp"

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

struct Digest {
  std::uint64_t h = 0xcbf29ce484222325ull;
  void word(std::uint64_t x) {
    h ^= x;
    h *= 0x100000001b3ull;
    h ^= h >> 29;
  }
  void value(double x) { word(std::isnan(x) ? 0x7ff8000000000000ull : bits(x)); }
};

/// 2^-k, exactly (0 <= k < 1023).
double two_to_minus(int k) {
  const std::uint64_t b = std::uint64_t(1023 - k) << 52;
  double x;
  std::memcpy(&x, &b, 8);
  return x;
}

double value(Rng& r, int style) {
  switch (style) {
    case 0: {
      const double u = r.unit();
      return u * 1.2 - 0.1;
    }
    case 1: return double(r.below(17)) / 16.0;
    case 2: return r.below(2) ? -0.0 : 0.0;
    case 3: {
      const double u = r.unit();
      return (u * 2 - 1) * 1e300;
    }
    case 4: {
      const double u = r.unit();
      return (u * 2 - 1) * 1e-300;
    }
    default: {
      const double u = r.unit();
      return (u * 2 - 1) * 1e3;
    }
  }
}

std::vector<double> pairs_of(Rng& r, std::size_t n) {
  const int style = int(r.below(6));
  std::vector<double> bd;
  for (std::size_t j = 0; j < n; ++j) {
    double b;
    if (r.below(10) == 0) {
      const int s = int(r.below(6));
      b = value(r, s);
    } else {
      b = value(r, style);
    }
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

/// -0 before +0, as Rust's total_cmp orders them (no NaN here).
bool before(double a, double b) { return a < b || (a == b && std::signbit(a) && !std::signbit(b)); }

}  // namespace

int main(int argc, char** argv) {
  const std::size_t cases = argc > 1 ? std::strtoull(argv[1], nullptr, 10) : 4000;
  Rng r{0x7e9a11ull};
  std::printf("tda-wasm representations fixture, format 1\n");
  std::printf("# Recorded by test/native/record_representations_fixture.cpp (em++ 4.0.15 -std=c++17 -O2\n");
  std::printf("# -ffp-contract=off, musl exp and pow) from test/native/representations_reference.hpp, on\n");
  std::printf("# 2026-10-16 at tda-wasm 9bbbef70; checked by rust/tda-core/tests/representations_cpp_oracle.rs.\n");
  std::printf("# L|I case input-digest values nans output-digest\n");
  std::printf("cases %zu seed 0x7e9a11\n", cases);
  for (std::size_t c = 0; c < cases; ++c) {
    {
      std::size_t n;
      if (r.below(8) == 0) n = r.below(400);
      else n = r.below(40);
      const std::vector<double> bd = pairs_of(r, n);
      std::size_t g;
      if (r.below(6) == 0) g = r.below(300);
      else g = r.below(24);
      std::vector<double> grid(g);
      const int gs = int(r.below(6));
      for (auto& x : grid) {
        if (r.below(4) == 0) {
          if (n == 0) x = 0.0;
          else x = bd[2 * r.below(n)];
        } else {
          x = value(r, gs);
        }
      }
      for (auto& x : grid) if (!std::isfinite(x)) x = 0.5;
      if (r.below(3) == 0) std::sort(grid.begin(), grid.end(), before);
      std::size_t span;
      if (r.below(4) == 0) span = 40;
      else span = 5;
      const std::size_t first = 1 + r.below(span);
      if (r.below(4) == 0) span = 30;
      else span = 4;
      const std::size_t last = first + r.below(span);
      Digest in;
      in.word(n);
      for (double x : bd) in.value(x);
      in.word(g);
      for (double x : grid) in.value(x);
      in.word(first);
      in.word(last);
      std::vector<double> tents;
      for (std::size_t j = 0; j < n; ++j)
        if (bd[2 * j] < bd[2 * j + 1] && !std::isinf(bd[2 * j + 1])) tents.insert(tents.end(), {bd[2 * j], bd[2 * j + 1]});
      Digest out;
      std::size_t count = 0, nans = 0;
      for (std::size_t k = first; k <= last; ++k) {
        const std::vector<double> lev = tdageom::persistence_landscape(tents.data(), tents.size() / 2, k, grid.data(), g);
        for (double x : lev) {
          out.value(x);
          ++count;
          if (std::isnan(x)) ++nans;
        }
      }
      std::printf("L %zu %016" PRIx64 " %zu %zu %016" PRIx64 "\n", c, in.h, count, nans, out.h);
    }
    {
      std::size_t n;
      if (r.below(10) == 0) n = r.below(300);
      else n = r.below(30);
      const std::vector<double> bd = pairs_of(r, n);
      std::size_t span;
      if (r.below(8) == 0) span = 65;
      else span = 9;
      const int rows = 1 + int(r.below(span));
      if (r.below(8) == 0) span = 65;
      else span = 9;
      const int cols = 1 + int(r.below(span));
      int s = int(r.below(6));
      const double b0 = value(r, s);
      s = int(r.below(6));
      const double p0 = value(r, s);
      double b1, p1;
      if (r.below(2)) {
        const double u = r.unit();
        b1 = b0 + (u * 2 + 1e-9);
      } else {
        const double u = r.unit();
        const int k = int(r.below(60));
        b1 = b0 + (1.0 + u) * two_to_minus(k);
      }
      if (r.below(2)) {
        const double u = r.unit();
        p1 = p0 + (u * 2 + 1e-9);
      } else {
        const double u = r.unit();
        const int k = int(r.below(60));
        p1 = p0 + (1.0 + u) * two_to_minus(k);
      }
      if (!(b1 > b0)) b1 = b0 + std::fabs(b0) + 1;
      if (!(p1 > p0)) p1 = p0 + std::fabs(p0) + 1;
      static const double sigmas[] = {0.1, 0.05, 0.01, 1.0, 10.0, 1e-3, 1e-150, 1e-300, 5e-324, 1e150};
      double sigma;
      if (r.below(2)) {
        sigma = sigmas[r.below(10)];
      } else {
        const double u = r.unit();
        const int k = int(r.below(40));  // 2^(k - 30) = 2^-(30 - k), k - 30 from -30 to 9
        sigma = k <= 30 ? (1.0 + u) * two_to_minus(30 - k) : (1.0 + u) * double(1u << (k - 30));
      }
      static const double powers[] = {1.0, 0.0, 2.0, 0.5, -1.0, 3.0, 40.0, -40.0};
      double wp;
      if (r.below(2)) {
        wp = powers[r.below(8)];
      } else {
        const double u = r.unit();
        wp = u * 6 - 3;
      }
      Digest in;
      in.word(n);
      for (double x : bd) in.value(x);
      in.word(std::uint64_t(rows));
      in.word(std::uint64_t(cols));
      for (double x : {b0, b1, p0, p1, sigma, wp}) in.value(x);
      const std::vector<double> img = tdageom::persistence_image(bd, rows, cols, b0, b1, p0, p1, sigma, wp);
      Digest out;
      std::size_t nans = 0;
      for (double x : img) {
        out.value(x);
        if (std::isnan(x)) ++nans;
      }
      std::printf("I %zu %016" PRIx64 " %zu %zu %016" PRIx64 "\n", c, in.h, img.size(), nans, out.h);
    }
  }
  return 0;
}
