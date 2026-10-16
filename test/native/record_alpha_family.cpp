// Records rust/tda-core/tests/fixtures/alpha_native/cpp_alpha_native.tsv and
// cgal_alpha.tsv: what the C++ weighted alpha builder (alpha_complex.hpp, the
// oracle of the Rust port; frozen older builder alpha_reference.hpp), the C++
// power sphere (spheres.hpp) and the C++ triangulation wrapper
// (regular_triangulation.hpp, the Rust triangulation through the C ABI) give
// on the inputs of test_alpha.cpp, test_alpha_fast.cpp and
// test_power_sphere_fast.cpp, so that the comparisons those native tests make
// outlive the C++ (rust/tda-core/tests/alpha_native_cpp.rs and
// spheres_native.rs regenerate the same inputs and require the same digests).
// cgal_alpha.tsv is alpha_fixture.hpp (generated from the CGAL-backed build by
// gen_alpha_fixture.mjs) written out as IEEE bits, unchanged.
//
// Build and run (from the repository root; links the Rust core for the
// triangulation, as test/native/run.sh does):
//   cargo build --manifest-path rust/Cargo.toml -p tda-core-c --release --locked
//   clang++ -std=c++17 -O1 -ffp-contract=off -Wall -Wextra \
//     -DTDD_SOURCE_DIR="\"$PWD/test/native\"" test/native/record_alpha_family.cpp \
//     rust/target/release/libtda_core_c.a -o /tmp/record_alpha_family
//   /tmp/record_alpha_family rust/tda-core/tests/fixtures/alpha_native
//
// The random inputs are the native tests' own: std::mt19937_64 and
// std::uniform_real_distribution<double>(0, 1) (libc++: one draw divided by
// 2^64), and the xorshift generators of test_alpha.cpp. Each input's digest
// is recorded, so a generator that drifts is told apart from an output that
// changed. While recording, the checks of the native tests are made again
// (bulk builder against the frozen one, both ways of computing the power
// sphere against the frozen copy); the recorder stops on any difference.
//
// Digest: FNV-1a 64 over little-endian u64 words; a double as its IEEE bits,
// every NaN as 0x7ff8000000000000 (the sign of a NaN is the host's).
#include "alpha_complex.hpp"
#include "alpha_fixture.hpp"
#include "alpha_reference.hpp"
#include "delaunay_cech.hpp"
#include "sphere_fixture.hpp"
#include "spheres.hpp"

#include <algorithm>
#include <array>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

struct Fnv {
  std::uint64_t h = 0xcbf29ce484222325ull;
  void byte(unsigned char b) { h = (h ^ b) * 0x100000001b3ull; }
  void u64(std::uint64_t v) {
    for (int k = 0; k < 8; ++k) byte(static_cast<unsigned char>(v >> (8 * k)));
  }
  void f64(double x) {
    std::uint64_t u;
    std::memcpy(&u, &x, 8);
    if (std::isnan(x)) u = 0x7ff8000000000000ull;
    u64(u);
  }
};

std::uint64_t bits(double x) {
  std::uint64_t u;
  std::memcpy(&u, &x, 8);
  return u;
}

std::string hex(double x) {
  char buf[32];
  std::snprintf(buf, sizeof buf, "%016" PRIx64, bits(x));
  return buf;
}

std::uint64_t coords_digest(const std::vector<double>& c) {
  Fnv h;
  h.u64(c.size());
  for (const double x : c) h.f64(x);
  return h.h;
}

// ---- the inputs of test_alpha_fast.cpp, verbatim --------------------------------

enum class Geogram { kReproducible, kVaries, kDuplicates };

struct Input {
  std::string name;
  std::vector<double> coords;
  Geogram geogram = Geogram::kReproducible;
};

std::vector<double> cube(int n, std::uint64_t seed, double wmax = 0, double scale = 1, double offset = 0) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0, 1);
  std::vector<double> c;
  for (int i = 0; i < n; ++i) {
    const double x = offset + scale * u(rng), y = offset + scale * u(rng), z = offset + scale * u(rng);
    c.insert(c.end(), {x, y, z, wmax * u(rng)});
  }
  return c;
}

std::vector<double> lattice(int k, int kind) {
  std::vector<double> c;
  for (int x = 0; x < k; ++x)
    for (int y = 0; y < k; ++y)
      for (int z = 0; z < k; ++z) {
        if (kind == 1 && (x + y + z) % 2 != 0) continue;
        const double w = kind == 3 ? ((x + y + z) % 2 == 0 ? 0.0 : 0.1) : 0.0;
        c.insert(c.end(), {double(x), double(y), double(z), w});
      }
  if (kind == 2) {
    for (int x = 0; x + 1 < k; ++x)
      for (int y = 0; y + 1 < k; ++y)
        for (int z = 0; z + 1 < k; ++z) c.insert(c.end(), {x + 0.5, y + 0.5, z + 0.5, 0.0});
  }
  return c;
}

std::vector<Input> fast_inputs() {
  std::vector<Input> in;
  in.push_back({"one_point", {0.5, -1, 2, 0}});
  in.push_back({"coincident_weighted", {1, 1, 1, 0.1, 1, 1, 1, 0.3, 1, 1, 1, 0.2}});
  in.push_back({"coincident_tied", {2, 2, 2, 0.2, 2, 2, 2, 0.2, 2, 2, 2, 0.1}});
  in.push_back({"two_points", {0, 0, 0, 0, 1, 0, 0, 0}});
  in.push_back({"collinear_middle_hidden", {0, 0, 0, 3, 1, 0, 0, 0, 2, 0, 0, 3}});
  in.push_back({"triangle", {0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0}});
  in.push_back({"square_cocircular", {0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0}});
  in.push_back({"tetra", {0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0}});
  in.push_back({"six_points_one_hidden", {0, 0, 0, 0, 4, 0, 0, 0, 0, 4, 0, 0, 0, 0, 4, 0, 1, 1, 1, 2, 1.1, 1, 1, 0}});
  {
    std::mt19937_64 rng(8);
    std::uniform_real_distribution<double> u(0, 1);
    std::vector<double> c;
    for (int i = 0; i < 30; ++i) {
      const double t = 3 * u(rng) - 1;
      c.insert(c.end(), {t, 2 * t, -t, 0.05 * u(rng)});
    }
    in.push_back({"collinear_weighted_30", c});
  }
  {
    std::mt19937_64 rng(20);
    std::uniform_real_distribution<double> u(0, 1);
    std::vector<double> c;
    for (int i = 0; i < 200; ++i) {
      const double s = 4 * u(rng) - 2, t = 4 * u(rng) - 2;
      c.insert(c.end(), {s, t, s + 0.5 * t, 0.05 * u(rng)});
    }
    in.push_back({"coplanar_weighted_200", c});
    std::vector<double> g;
    for (int x = 0; x < 9; ++x)
      for (int y = 0; y < 9; ++y) g.insert(g.end(), {double(x), double(y), 0, 0});
    in.push_back({"coplanar_grid_9x9", g, Geogram::kVaries});
  }
  in.push_back({"uniform_500", cube(500, 1)});
  in.push_back({"uniform_weighted_500", cube(500, 2, 0.002)});
  in.push_back({"uniform_hidden_heavy_500", cube(500, 3, 0.05)});
  in.push_back({"sphere_fixture", sphere_3d_alpha_coords()});
  {
    auto a = cube(150, 4), b = cube(150, 5, 0, 1, 1000);
    a.insert(a.end(), b.begin(), b.end());
    in.push_back({"two_clusters", a});
    auto slab = cube(300, 6);
    for (std::size_t i = 0; i < slab.size(); i += 4) slab[i + 2] *= 1e-7;
    in.push_back({"thin_slab", slab});
    in.push_back({"offset_1e5", cube(300, 7, 0.001, 1, 1e5)});
  }
  in.push_back({"cubic_6", lattice(6, 0)});
  in.push_back({"fcc_7", lattice(7, 1)});
  in.push_back({"bcc_5", lattice(5, 2)});
  in.push_back({"cubic_weighted_6", lattice(6, 3)});
  in.push_back({"huge_weights_inf", cube(30, 30, 1e200)});
  in.push_back({"huge_weights_nan", cube(30, 31, 1e200, 1e-100)});
  {
    auto c = cube(200, 9);
    for (int i = 0; i < 40; ++i) c.insert(c.end(), {c[20 * i], c[20 * i + 1], c[20 * i + 2], c[20 * i + 3]});
    in.push_back({"uniform_with_duplicates", c, Geogram::kDuplicates});
    auto g = lattice(4, 0);
    const auto copy = g;
    g.insert(g.end(), copy.begin(), copy.begin() + 40);
    in.push_back({"cubic_with_duplicates", g, Geogram::kDuplicates});
  }
  in.push_back({"uniform_20000", cube(20000, 10)});
  {
    std::mt19937_64 rng(66);
    std::uniform_real_distribution<double> u(0, 1);
    std::vector<double> c;
    for (int i = 0; i < 70000; ++i) {
      const double s = u(rng), t = u(rng);
      c.insert(c.end(), {s, t, 0.25 * s - 0.5 * t, 0.0});
    }
    in.push_back({"coplanar_70000", c});
  }
  return in;
}

// test_alpha_fast.cpp's shared triangulation of input with exact duplicates.
tdageom::detail_alpha::AlphaCells duplicate_cells(const std::vector<double>& coords) {
  const std::size_t n = coords.size() / 4;
  std::map<std::array<double, 4>, std::vector<int>> groups;
  std::vector<std::array<double, 4>> order;
  for (std::size_t i = 0; i < n; ++i) {
    const std::array<double, 4> key{coords[4 * i], coords[4 * i + 1], coords[4 * i + 2], coords[4 * i + 3]};
    auto& g = groups[key];
    if (g.empty()) order.push_back(key);
    g.push_back(int(i));
  }
  std::vector<double> distinct;
  std::vector<int> survivor;
  for (std::size_t k = 0; k < order.size(); ++k) {
    const auto& g = groups[order[k]];
    distinct.insert(distinct.end(), order[k].begin(), order[k].end());
    survivor.push_back(k % 2 == 0 ? g.front() : g.back());
  }
  const auto base = tdageom::detail_alpha::alpha_cells(distinct);
  tdageom::detail_alpha::AlphaCells out;
  out.rank = base.rank;
  out.best = survivor[std::size_t(base.best)];
  out.is_hidden.assign(n, 1);
  for (std::size_t k = 0; k < survivor.size(); ++k) {
    if (base.rank == 0 || !base.is_hidden[k]) out.is_hidden[std::size_t(survivor[k])] = 0;
  }
  for (const int v : base.cells) out.cells.push_back(survivor[std::size_t(v)]);
  return out;
}

alpha_reference::Cells to_reference(const tdageom::detail_alpha::AlphaCells& c) {
  alpha_reference::Cells r;
  r.rank = c.rank;
  r.best = c.best;
  r.is_hidden = c.is_hidden;
  const std::size_t m = std::size_t(c.rank) + 1;
  if (c.rank > 0) {
    for (std::size_t i = 0; i < c.cells.size(); i += m)
      r.cells.emplace_back(c.cells.begin() + std::ptrdiff_t(i), c.cells.begin() + std::ptrdiff_t(i + m));
  }
  return r;
}

bool same_stream(const std::vector<tdageom::AlphaSimplex>& a, const std::vector<alpha_reference::AlphaSimplex>& b) {
  if (a.size() != b.size()) return false;
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (a[i].vertices != b[i].vertices) return false;
    if (std::memcmp(&a[i].filtration, &b[i].filtration, sizeof(double)) != 0) return false;
  }
  return true;
}

[[noreturn]] void fail(const std::string& what) {
  std::fprintf(stderr, "record_alpha_family: %s\n", what.c_str());
  std::exit(1);
}

// ---- digests ----------------------------------------------------------------------

/// rank, best, hidden flags, the cells as returned, then the cells sorted
/// (each cell's ids ascending, cells in lexicographic order).
std::pair<std::uint64_t, std::uint64_t> cells_digests(const tdageom::detail_alpha::AlphaCells& c) {
  Fnv raw, sorted;
  for (Fnv* h : {&raw, &sorted}) {
    h->u64(std::uint64_t(std::int64_t(c.rank)));
    h->u64(std::uint64_t(std::int64_t(c.best)));
    h->u64(c.is_hidden.size());
    for (const char x : c.is_hidden) h->u64(x ? 1 : 0);
  }
  raw.u64(c.cells.size());
  for (const int v : c.cells) raw.u64(std::uint64_t(std::uint32_t(v)));
  const std::size_t m = std::size_t(c.rank) + 1;
  std::vector<std::vector<int>> cells;
  if (c.rank > 0) {
    for (std::size_t i = 0; i < c.cells.size(); i += m) {
      std::vector<int> cell(c.cells.begin() + std::ptrdiff_t(i), c.cells.begin() + std::ptrdiff_t(i + m));
      std::sort(cell.begin(), cell.end());
      cells.push_back(cell);
    }
  }
  std::sort(cells.begin(), cells.end());
  sorted.u64(cells.size());
  for (const auto& cell : cells)
    for (const int v : cell) sorted.u64(std::uint64_t(std::uint32_t(v)));
  return {raw.h, sorted.h};
}

std::uint64_t filtration_digest(const tdageom::AlphaFiltration& f) {
  Fnv h;
  h.u64(std::uint64_t(std::int64_t(f.dimension)));
  for (int d = 0; d < 4; ++d) {
    h.u64(f.simplices[d].size());
    for (const int v : f.simplices[d]) h.u64(std::uint64_t(std::uint32_t(v)));
    h.u64(f.facets[d].size());
    for (const std::uint32_t x : f.facets[d]) h.u64(x);
    h.u64(f.values[d].size());
    for (const double x : f.values[d]) h.f64(x);
  }
  return h.h;
}

std::uint64_t order_digest(const tdageom::AlphaFiltrationOrder& o) {
  Fnv h;
  for (int d = 0; d < 5; ++d) h.u64(o.base[d]);
  h.u64(o.order.size());
  for (const std::uint32_t x : o.order) h.u64(x);
  h.u64(o.rank.size());
  for (const std::uint32_t x : o.rank) h.u64(x);
  return h.h;
}

/// The native test's cutoffs (the median and the tenth percentile of the
/// non-NaN values, below every edge, unbounded) and the two of its other
/// tests (0.01, 0.05).
std::vector<double> cutoffs_for(const tdageom::AlphaFiltration& f) {
  std::vector<double> values;
  for (int d = 0; d <= f.dimension; ++d)
    for (const double v : f.values[d])
      if (!std::isnan(v)) values.push_back(v);
  std::sort(values.begin(), values.end());
  std::vector<double> cut = {kInf};
  if (!values.empty()) {
    cut.push_back(values[values.size() / 2]);
    cut.push_back(values[values.size() / 10]);
  }
  cut.push_back(1e-300);
  cut.push_back(0.01);
  cut.push_back(0.05);
  return cut;
}

void print_orders(std::FILE* out, const char* tag, const std::string& name, const tdageom::AlphaFiltration& f) {
  for (const double cut : cutoffs_for(f)) {
    try {
      const auto o = tdageom::filtration_order(f, cut);
      std::fprintf(out, "%s\t%s\t%s\tok\t%016" PRIx64 "\t%zu\n", tag, name.c_str(), hex(cut).c_str(), order_digest(o),
                   o.order.size());
    } catch (const std::exception& e) {
      std::fprintf(out, "%s\t%s\t%s\terr\t%s\n", tag, name.c_str(), hex(cut).c_str(), e.what());
    }
  }
}

// ---- test_power_sphere_fast.cpp's frozen copy, verbatim -----------------------------

namespace frozen {

using tdageom::Ball;
using tdageom::WeightedPoint;

inline double dot(const std::array<double, 3>& a, const std::array<double, 3>& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline std::array<double, 3> sub(const std::array<double, 3>& a, const std::array<double, 3>& b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
inline double dist2(const std::array<double, 3>& a, const std::array<double, 3>& b) {
  const auto d = sub(a, b);
  return dot(d, d);
}
inline int solve(double A[3][3], double b[3], int k, const double col_scale[3], double x[3],
                 double tol_factor = 1e-12) {
  int perm[3] = {0, 1, 2};
  for (int col = 0; col < k; ++col) {
    int piv = col;
    for (int r = col + 1; r < k; ++r) {
      if (std::fabs(A[perm[r]][col]) > std::fabs(A[perm[piv]][col])) piv = r;
    }
    std::swap(perm[col], perm[piv]);
    const double p = A[perm[col]][col];
    if (std::fabs(p) <= tol_factor * (col_scale[col] > 0 ? col_scale[col] : 1.0)) return col;
    for (int r = col + 1; r < k; ++r) {
      const double f = A[perm[r]][col] / p;
      for (int c = col; c < k; ++c) A[perm[r]][c] -= f * A[perm[col]][c];
      b[perm[r]] -= f * b[perm[col]];
    }
  }
  for (int col = k - 1; col >= 0; --col) {
    double s = b[perm[col]];
    for (int c = col + 1; c < k; ++c) s -= A[perm[col]][c] * x[c];
    x[col] = s / A[perm[col]][col];
  }
  return -1;
}
inline Ball power_sphere(const std::vector<WeightedPoint>& wps) {
  if (wps.empty()) throw std::invalid_argument("power_sphere: need at least one point");
  const std::size_t k = wps.size() - 1;
  const auto& p0 = wps[0].p;
  if (k == 0) return {p0, -wps[0].w};
  std::array<double, 3> v[3];
  double A[3][3] = {}, b[3] = {}, lambda[3] = {}, col_scale[3] = {};
  for (std::size_t i = 0; i < k; ++i) v[i] = sub(wps[i + 1].p, p0);
  const auto fill = [&] {
    for (std::size_t i = 0; i < k; ++i) {
      for (std::size_t j = 0; j < k; ++j) A[i][j] = 2.0 * dot(v[i], v[j]);
      b[i] = dot(v[i], v[i]) - wps[i + 1].w + wps[0].w;
      col_scale[i] = A[i][i];
    }
  };
  const auto make_ball = [&] {
    Ball ball;
    ball.center = p0;
    for (std::size_t i = 0; i < k; ++i) {
      for (int c = 0; c < 3; ++c) ball.center[c] += lambda[i] * v[i][c];
    }
    ball.r2 = dist2(ball.center, p0) - wps[0].w;
    return ball;
  };
  fill();
  const int bad_col = solve(A, b, static_cast<int>(k), col_scale, lambda);
  if (bad_col < 0) return make_ball();
  std::vector<WeightedPoint> reduced(wps);
  reduced.erase(reduced.begin() + (bad_col + 1));
  const Ball s = frozen::power_sphere(reduced);
  const WeightedPoint& dropped = wps[bad_col + 1];
  const double residual = dist2(dropped.p, s.center) - s.r2 - dropped.w;
  double scale = std::fabs(s.r2) + std::fabs(dropped.w);
  for (std::size_t i = 0; i < k; ++i) scale = std::max(scale, col_scale[i]);
  if (std::fabs(residual) <= 1e-6 * (scale > 0 ? scale : 1.0)) return s;
  fill();
  if (solve(A, b, static_cast<int>(k), col_scale, lambda, 0.0) < 0) return make_ball();
  return s;
}

}  // namespace frozen

bool same_ball(const tdageom::Ball& a, const tdageom::Ball& b) {
  return bits(a.r2) == bits(b.r2) && bits(a.center[0]) == bits(b.center[0]) && bits(a.center[1]) == bits(b.center[1]) &&
         bits(a.center[2]) == bits(b.center[2]);
}

void record_power_spheres(std::FILE* out) {
  Fnv in_h[4][8], out_h[4][8];
  std::size_t counts[4][8] = {};
  std::mt19937_64 rng(20261005);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  for (int trial = 0; trial < 60000; ++trial) {
    const int count = 1 + trial % 4;
    const int kind = (trial / 4) % 8;
    std::vector<tdageom::WeightedPoint> wps(static_cast<std::size_t>(count));
    for (auto& w : wps) {
      w.p = {u(rng), u(rng), u(rng)};
      w.w = kind >= 6 ? 0.01 * u(rng) : 0.0;
    }
    if (kind == 1 && count >= 2) wps[std::size_t(count - 1)].p = wps[0].p;
    if (kind == 2 && count >= 3) {
      for (int i = 2; i < count; ++i) {
        const double t = 3 * u(rng) - 1;
        for (int d = 0; d < 3; ++d)
          wps[std::size_t(i)].p[std::size_t(d)] =
              wps[0].p[std::size_t(d)] + t * (wps[1].p[std::size_t(d)] - wps[0].p[std::size_t(d)]);
      }
    }
    if (kind == 3 && count == 4) {
      const double a = u(rng), b = u(rng);
      for (int d = 0; d < 3; ++d)
        wps[3].p[std::size_t(d)] = wps[0].p[std::size_t(d)] + a * (wps[1].p[std::size_t(d)] - wps[0].p[std::size_t(d)]) +
                                   b * (wps[2].p[std::size_t(d)] - wps[0].p[std::size_t(d)]);
    }
    if (kind == 4 && count >= 3) {
      for (int d = 0; d < 3; ++d)
        wps[std::size_t(count - 1)].p[std::size_t(d)] =
            0.5 * (wps[0].p[std::size_t(d)] + wps[1].p[std::size_t(d)]) + 1e-13 * u(rng);
    }
    if (kind == 5) {
      for (auto& w : wps)
        for (auto& x : w.p) x = std::floor(4 * x) / 4;
    }
    if (kind == 7) {
      for (auto& w : wps)
        for (auto& x : w.p) x += 1e6;
    }
    const tdageom::Ball want = frozen::power_sphere(wps);
    const tdageom::Ball got = tdageom::power_sphere(wps.data(), wps.size());
    const tdageom::Ball got_vector = tdageom::power_sphere(wps);
    if (!same_ball(want, got) || !same_ball(want, got_vector)) fail("power sphere differs from the frozen copy");
    Fnv& hi = in_h[count - 1][kind];
    Fnv& ho = out_h[count - 1][kind];
    for (const auto& w : wps) {
      for (const double x : w.p) hi.f64(x);
      hi.f64(w.w);
    }
    for (const double x : got.center) ho.f64(x);
    ho.f64(got.r2);
    ++counts[count - 1][kind];
  }
  for (int c = 0; c < 4; ++c)
    for (int k = 0; k < 8; ++k)
      std::fprintf(out, "psphere\t%d\t%d\t%zu\t%016" PRIx64 "\t%016" PRIx64 "\n", c + 1, k, counts[c][k], in_h[c][k].h,
                   out_h[c][k].h);
}


// ---- benchmarks/alpha_dcech/bench.cpp's inputs, verbatim (its `check` mode
// compared the C++ with the Rust on them) ------------------------------------------

struct SplitMix {
  std::uint64_t s;
  explicit SplitMix(std::uint64_t seed) : s(seed) {}
  double operator()() {
    std::uint64_t z = (s += 0x9e3779b97f4a7c15ull);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return double((z ^ (z >> 31)) >> 11) / 9007199254740992.0;
  }
};

struct BenchInput {
  std::string name;
  bool alpha;
  int dim;
  std::vector<double> data;
};

std::vector<BenchInput> bench_inputs() {
  std::vector<BenchInput> in;
  const auto uniform = [](std::size_t n, int d, std::uint64_t seed, double wmax) {
    SplitMix u(seed);
    std::vector<double> c;
    for (std::size_t i = 0; i < n; ++i) {
      for (int k = 0; k < d; ++k) c.push_back(u());
      if (wmax >= 0) c.push_back(wmax * u());
    }
    return c;
  };
  for (const std::size_t n : {100u, 1000u, 10000u, 50000u})
    in.push_back({"alpha_uniform_" + std::to_string(n), true, 3, uniform(n, 3, 11 + n, 0)});
  in.push_back({"alpha_weighted_10000", true, 3, uniform(10000, 3, 12, 1e-3)});
  {
    std::vector<double> g;
    for (int x = 0; x < 20; ++x)
      for (int y = 0; y < 20; ++y)
        for (int z = 0; z < 20; ++z) g.insert(g.end(), {double(x), double(y), double(z), 0.0});
    in.push_back({"alpha_grid_20", true, 3, g});
  }
  {
    SplitMix u(13);
    std::vector<double> p;
    const double o[3] = {0.3, -0.2, 0.5}, a[3] = {0.6, 0.48, 0}, b[3] = {-0.36, 0.48, 0.8};
    for (int i = 0; i < 20000; ++i) {
      const double s = u(), t = u();
      for (int d = 0; d < 3; ++d) p.push_back(o[d] + s * a[d] + t * b[d]);
      p.push_back(0.0);
    }
    in.push_back({"alpha_coplanar_20000", true, 3, p});
  }
  in.push_back({"dcech_1d_100000", false, 1, uniform(100000, 1, 21, -1)});
  in.push_back({"dcech_2d_50000", false, 2, uniform(50000, 2, 22, -1)});
  in.push_back({"dcech_3d_100", false, 3, uniform(100, 3, 23, -1)});
  in.push_back({"dcech_3d_10000", false, 3, uniform(10000, 3, 24, -1)});
  in.push_back({"dcech_3d_50000", false, 3, uniform(50000, 3, 25, -1)});
  return in;
}

void record_bench(std::FILE* out) {
  for (const auto& x : bench_inputs()) {
    tdageom::AlphaFiltration f;
    tdageom::AlphaFiltrationOrder o;
    std::size_t repairs = 0, merged = 0;
    if (x.alpha) {
      f = tdageom::weighted_alpha_filtration_3d(x.data);
      o = tdageom::filtration_order(f, kInf);
    } else {
      auto dc = tdageom::delaunay_cech_filtration(x.data, x.dim);
      f = std::move(dc.filtration);
      repairs = dc.repairs;
      merged = dc.merged_points;
      o = tdageom::delaunay_cech_order(f, kInf, 3);
    }
    std::fprintf(out, "bench\t%s\t%s\t%d\t%016" PRIx64 "\t%016" PRIx64 "\t%016" PRIx64 "\t%zu\t%zu\t%zu\n",
                 x.name.c_str(), x.alpha ? "alpha" : "dcech", x.dim, coords_digest(x.data), filtration_digest(f),
                 order_digest(o), o.order.size(), repairs, merged);
  }
}

// ---- test_alpha.cpp's inputs ------------------------------------------------------

std::vector<double> xorshift_cloud(std::uint64_t seed, int n, double scale, double wscale) {
  std::uint64_t st = seed;
  auto rnd = [&st]() {
    st ^= st << 13;
    st ^= st >> 7;
    st ^= st << 17;
    return static_cast<double>(static_cast<std::int64_t>(st)) / static_cast<double>(INT64_MAX);
  };
  std::vector<double> coords;
  for (int i = 0; i < n; ++i) {
    const double x = rnd() * scale;
    const double y = rnd() * scale;
    const double z = rnd() * scale;
    const double w = std::fabs(rnd()) * wscale;
    coords.insert(coords.end(), {x, y, z, w});
  }
  return coords;
}

void record_filtration(std::FILE* out, const char* tag, const std::string& name, const std::vector<double>& coords) {
  std::fprintf(out, "input\t%s\t%zu\t%016" PRIx64 "\n", name.c_str(), coords.size() / 4, coords_digest(coords));
  try {
    const auto cells = tdageom::detail_alpha::alpha_cells(coords);
    const auto [raw, sorted] = cells_digests(cells);
    std::fprintf(out, "cells\t%s\t%016" PRIx64 "\t%016" PRIx64 "\n", name.c_str(), raw, sorted);
    const auto f = tdageom::detail_alpha::filtration_from_cells(coords, cells);
    std::size_t total = 0;
    for (int d = 0; d <= f.dimension; ++d) total += f.count(d);
    std::fprintf(out, "%s\t%s\t%016" PRIx64 "\t%zu\n", tag, name.c_str(), filtration_digest(f), total);
    print_orders(out, "order", name, f);
  } catch (const std::exception& e) {
    std::fprintf(out, "%s\t%s\terr\t%s\n", tag, name.c_str(), e.what());
  }
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: record_alpha_family <output directory>\n");
    return 2;
  }
  const std::string dir = argv[1];
  std::FILE* out = std::fopen((dir + "/cpp_alpha_native.tsv").c_str(), "w");
  if (!out) fail("cannot open cpp_alpha_native.tsv");
  std::fprintf(out,
               "# Recorded by test/native/record_alpha_family.cpp (see its header) on 2026-10-16 from base commit\n"
               "# 9bbbef70: the C++ weighted alpha builder test/native/alpha_complex.hpp (checked against the\n"
               "# frozen alpha_reference.hpp while recording), the C++ power sphere of test/native/spheres.hpp\n"
               "# and the triangulation wrapper test/native/regular_triangulation.hpp, built with clang++\n"
               "# -std=c++17 -O1 -ffp-contract=off and linked with rust/tda-core-c (release). Read by\n"
               "# rust/tda-core/tests/alpha_native_cpp.rs and spheres_native.rs.\n"
               "# input <name> <points> <coords digest>; cells <name> <raw digest> <sorted digest>;\n"
               "# filt|shared|props <name> <filtration digest> <simplices> | <name> err <message>;\n"
               "# order|sorder <name> <cut bits> ok <order digest> <kept> | err <message>;\n"
               "# error <index> <message>; extreme <scale bits> <tetrahedra> <sorted tets digest>;\n"
               "# psphere <count> <kind> <trials> <inputs digest> <outputs digest>;\n"
               "# bench <name> alpha|dcech <dim> <input digest> <filtration digest> <order digest> <kept>\n"
               "#   <repairs> <merged> (the inputs of benchmarks/alpha_dcech/bench.cpp, delaunay_cech.hpp for dcech).\n");

  // test_alpha_fast.cpp: every input, its triangulation stage, its filtration
  // and its order at six cutoffs; the duplicates also on the shared
  // triangulation (filtration_from_cells of duplicate_cells).
  for (const auto& in : fast_inputs()) {
    // The native test's checks, made again: bookkeeping against the frozen
    // builder on one triangulation, the triangulation stage against the
    // frozen one where Geogram reproduced it, the entry point end to end.
    const auto cells = in.geogram == Geogram::kDuplicates ? duplicate_cells(in.coords)
                                                          : tdageom::detail_alpha::alpha_cells(in.coords);
    const auto ref_cells = to_reference(cells);
    const auto filtration = tdageom::detail_alpha::filtration_from_cells(in.coords, cells);
    {
      std::vector<double> values;
      for (int d = 0; d <= filtration.dimension; ++d)
        for (const double v : filtration.values[d])
          if (!std::isnan(v)) values.push_back(v);
      std::sort(values.begin(), values.end());
      std::vector<double> cuts = {kInf};
      if (!values.empty()) {
        cuts.push_back(values[values.size() / 2]);
        cuts.push_back(values[values.size() / 10]);
      }
      cuts.push_back(1e-300);
      for (const double cut : cuts) {
        const auto want = ref_cells.rank == 0 ? alpha_reference::weighted_alpha_complex_3d(in.coords, cut)
                                              : alpha_reference::bookkeeping(in.coords, ref_cells, cut);
        if (!same_stream(tdageom::alpha_simplices(filtration, cut), want)) fail(in.name + ": bookkeeping differs");
      }
    }
    if (in.geogram == Geogram::kReproducible) {
      const auto want = alpha_reference::triangulate(in.coords);
      auto norm = [](std::vector<std::vector<int>> c) {
        for (auto& x : c) std::sort(x.begin(), x.end());
        std::sort(c.begin(), c.end());
        return c;
      };
      if (!(ref_cells.rank == want.rank && ref_cells.best == want.best && ref_cells.is_hidden == want.is_hidden &&
            norm(ref_cells.cells) == norm(want.cells)))
        fail(in.name + ": triangulation differs from the frozen one");
      for (const double cut : {kInf, 0.01}) {
        if (!same_stream(tdageom::weighted_alpha_complex_3d(in.coords, cut),
                         alpha_reference::weighted_alpha_complex_3d(in.coords, cut)))
          fail(in.name + ": entry point differs from the frozen one");
      }
    }
    record_filtration(out, "filt", in.name, in.coords);
    if (in.geogram == Geogram::kDuplicates) {
      const auto shared = duplicate_cells(in.coords);
      const auto [raw, sorted] = cells_digests(shared);
      std::fprintf(out, "scells\t%s\t%016" PRIx64 "\t%016" PRIx64 "\n", in.name.c_str(), raw, sorted);
      const auto f = tdageom::detail_alpha::filtration_from_cells(in.coords, shared);
      std::size_t total = 0;
      for (int d = 0; d <= f.dimension; ++d) total += f.count(d);
      std::fprintf(out, "shared\t%s\t%016" PRIx64 "\t%zu\n", in.name.c_str(), filtration_digest(f), total);
      print_orders(out, "sorder", in.name, f);
    }
  }

  // test_alpha_fast.cpp entry_point_errors_match_reference: the builder's
  // refusals (the frozen builder gives the same text).
  {
    const std::vector<std::vector<double>> bad = {{}, {0, 0, 0}, {0, 0, 0, 0, 1, 0, 0, -1}};
    for (std::size_t i = 0; i < bad.size(); ++i) {
      std::string got, want;
      try {
        tdageom::weighted_alpha_filtration_3d(bad[i]);
      } catch (const std::exception& e) {
        got = e.what();
      }
      try {
        alpha_reference::weighted_alpha_complex_3d(bad[i]);
      } catch (const std::exception& e) {
        want = e.what();
      }
      if (got.empty() || got != want) fail("refusal differs from the frozen builder's");
      std::fprintf(out, "error\t%zu\t%s\n", i, got.c_str());
    }
  }

  // test_alpha_fast.cpp extreme_scale_is_triangulated: the tetrahedra of
  // cube(30, 3) at five scales.
  for (const double scale : {1.0, 1e-150, 1e-80, 1e80, 1e150}) {
    const auto rt = tdageom::regular_triangulation_3d(cube(30, 3, 0, scale));
    std::vector<std::array<int, 4>> tets = rt.tets;
    for (auto& t : tets) std::sort(t.begin(), t.end());
    std::sort(tets.begin(), tets.end());
    Fnv h;
    h.u64(tets.size());
    for (const auto& t : tets)
      for (const int v : t) h.u64(std::uint64_t(v));
    std::fprintf(out, "extreme\t%s\t%zu\t%016" PRIx64 "\n", hex(scale).c_str(), rt.tets.size(), h.h);
  }

  // test_alpha.cpp: its clouds.
  record_filtration(out, "props", "gabriel_tetra", {0, 0, 0, 0.1, 1, 0, 0, 0.0, 0, 1, 0, 0.2, 0, 0, 1, 0.05});
  record_filtration(out, "props", "xorshift_999983", xorshift_cloud(999983, 30, 3, 0.2));
  record_filtration(out, "props", "xorshift_5550123", xorshift_cloud(5550123, 35, 2, 0.25));
  record_filtration(out, "props", "xorshift_778899", xorshift_cloud(778899, 30, 2, 0.2));
  {
    std::vector<double> grid;
    for (int x = 0; x < 3; ++x)
      for (int y = 0; y < 3; ++y) grid.insert(grid.end(), {double(x), double(y), 0.0, 0.0});
    record_filtration(out, "props", "grid_3x3", grid);
  }
  record_filtration(out, "props", "coincident_three", {1, 1, 1, 0.1, 1, 1, 1, 0.3, 1, 1, 1, 0.2});
  {
    const auto sphere = sphere_3d_alpha_coords();
    std::fprintf(out, "sphere\t");
    for (std::size_t i = 0; i < sphere.size(); ++i) std::fprintf(out, "%s%s", i ? "," : "", hex(sphere[i]).c_str());
    std::fprintf(out, "\n");  // its filtration is the input "sphere_fixture" above
  }

  // test_power_sphere_fast.cpp: 60,000 power spheres, by count and kind.
  record_power_spheres(out);

  // benchmarks/alpha_dcech/bench.cpp: the large inputs, whole filtration and
  // unbounded order.
  record_bench(out);
  std::fclose(out);

  // alpha_fixture.hpp (the CGAL-backed build's output) as IEEE bits.
  std::FILE* cgal = std::fopen((dir + "/cgal_alpha.tsv").c_str(), "w");
  if (!cgal) fail("cannot open cgal_alpha.tsv");
  std::fprintf(cgal,
               "# test/native/alpha_fixture.hpp (generated by test/native/gen_alpha_fixture.mjs from the\n"
               "# CGAL-backed (GPL) WASM build of tda-wasm; GUDHI's alpha complex on CGAL's exact regular\n"
               "# triangulation), written out unchanged as IEEE-754 bits by\n"
               "# test/native/record_alpha_family.cpp on 2026-10-16 (base commit 9bbbef70). Read by\n"
               "# rust/tda-core/tests/alpha_native_cpp.rs, which requires what test_alpha.cpp required:\n"
               "# the same simplices, every value within 1e-9 * (1 + |value|).\n"
               "# Line: <name> <coords bits, x y z w per point> <simplices, ids ascending, ';' between>\n"
               "#       <values bits>; simplices sorted by dimension, then lexicographically.\n");
  for (const auto& c : alpha_fixture_cases()) {
    std::fprintf(cgal, "%s\t", c.name.c_str());
    for (std::size_t i = 0; i < c.coords.size(); ++i) std::fprintf(cgal, "%s%s", i ? "," : "", hex(c.coords[i]).c_str());
    std::fprintf(cgal, "\t");
    for (std::size_t i = 0; i < c.simplices.size(); ++i) {
      if (i) std::fprintf(cgal, ";");
      for (std::size_t j = 0; j < c.simplices[i].size(); ++j)
        std::fprintf(cgal, "%s%d", j ? "," : "", c.simplices[i][j]);
    }
    std::fprintf(cgal, "\t");
    for (std::size_t i = 0; i < c.filtrations.size(); ++i)
      std::fprintf(cgal, "%s%s", i ? "," : "", hex(c.filtrations[i]).c_str());
    std::fprintf(cgal, "\n");
  }
  std::fclose(cgal);
  return 0;
}
