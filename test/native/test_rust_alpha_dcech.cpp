// The Rust weighted alpha and Delaunay–Čech builders (rust/tda-core/src/alpha,
// through the probes of rust/tda-core-c/src/alpha.rs) against the C++ they
// replaced on 2026-10-15, kept here as the oracle (alpha_complex.hpp,
// delaunay_cech.hpp, with the C++ power sphere of spheres.hpp and the C++
// Čech value rule of cech_complex.hpp), compiled as this suite compiles
// everything (-ffp-contract=off: the arithmetic of the WebAssembly build).
// Both sides triangulate with the same Rust triangulation
// (src/geom/regular_triangulation.hpp calls it), so what is compared is the
// builders. Every comparison is on the bits:
//
//   A  weighted alpha: the whole filtration before the cutoff (dimension,
//      every simplex, facet table and value, NaN where the C++ has NaN), the
//      documented order of what the cutoff keeps (bases, order, ranks), and
//      the refusal (status and message), on uniform, weighted (hidden
//      sites, one site far heavier than the cloud is wide, W up to 2^1022),
//      lattice, repeated, coplanar, collinear, coincident, extreme scale,
//      overflowing, near-degenerate and non-finite input
//   B  Delaunay–Čech: the same, plus the repair and merge counters, in
//      dimension 1 to 3, with cutoffs and dimension caps
// Since 2026-10-16 the Rust measures the affine rank about a point where the
// C++'s rounded centroid could overestimate it (far from the origin): where the
// two differ, the Rust's rank must be the exact rank (tda_probe_exact_rank) and
// the C++'s higher; such cases are counted as "rank fixed", not compared.
//
//   C  end to end: the diagram over Z/2 (and Z/3 on a third of the inputs)
//      of the Rust complex by the Rust reducer, against the C++ reducer
//      (twist_persistence.hpp, which the module's reducer was proven equal
//      to) on the oracle's complex through AlphaOrderedView, pair by pair
//
// The sizes scale with TDA_DIFF_SCALE (default 1, a few seconds under the
// sanitizers; the report's large run used 50).
#include "tdd.hpp"

#include "alpha_complex.hpp"
#include "delaunay_cech.hpp"
#include "twist_persistence.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <stdexcept>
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
std::uint32_t tda_probe_exact_rank(const double* coords, std::size_t len);
TdaResult tda_probe_bulk_pairs(const double* points, std::size_t len, std::uint32_t dim, double max_value,
                               std::int32_t max_simplex_dimension, std::int32_t field);
}

namespace {

int scale() {
  const char* s = std::getenv("TDA_DIFF_SCALE");
  const int v = s ? std::atoi(s) : 1;
  return v > 0 ? v : 1;
}

std::uint64_t bits(double x) {
  std::uint64_t u;
  std::memcpy(&u, &x, sizeof u);
  return u;
}

bool same(double a, double b) { return (std::isnan(a) && std::isnan(b)) || bits(a) == bits(b); }

/// splitmix64, uniform in [0, 1).
struct Rng {
  std::uint64_t s;
  explicit Rng(std::uint64_t seed) : s(seed) {}
  double operator()() {
    std::uint64_t z = (s += 0x9e3779b97f4a7c15ull);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    z ^= z >> 31;
    return double(z >> 11) / 9007199254740992.0;
  }
  std::size_t below(std::size_t n) { return std::size_t((*this)() * double(n)) % n; }
};

struct Count {
  std::size_t cases = 0, differing = 0, refusals = 0, simplices = 0, pairs = 0, rank_fixed = 0;
  std::map<std::string, std::size_t> by_kind;
  void add(bool ok, const std::string& what) {
    ++cases;
    if (!ok) {
      ++differing;
      const std::string kind = what.substr(0, what.find(':'));
      if (by_kind[kind]++ < 3) std::printf("    differs: %s\n", what.c_str());
    }
  }
  void print(const char* part) const {
    std::printf("  %s: %zu cases, %zu simplices, %zu pairs, %zu refusals, %zu rank fixed, %zu differing\n", part, cases,
                simplices, pairs, refusals, rank_fixed, differing);
    for (const auto& [kind, count] : by_kind) std::printf("    %s: %zu differing\n", kind.c_str(), count);
  }
};

/// The C++ exception's status in the Rust C ABI's terms.
std::uint32_t status_of(const std::exception& e) {
  if (dynamic_cast<const std::invalid_argument*>(&e) || dynamic_cast<const std::domain_error*>(&e)) return 1;
  return 2;  // std::length_error, std::runtime_error
}

struct Oracle {
  bool ok = false;
  std::string error;
  std::uint32_t status = 0;
  tdageom::AlphaFiltration f;
  tdageom::AlphaFiltrationOrder o;
  std::size_t repairs = 0, merged = 0;
};

/// Rust probe against the oracle: same refusal, or the same filtration and
/// order bit for bit.
bool compare(const Oracle& want, const TdaProbeBulk& got, bool counters, Count& c, std::string& why) {
  if (!want.ok || got.status != 0) {
    const std::string msg = got.error ? std::string(got.error, got.error_len) : std::string();
    if (want.ok != (got.status == 0)) {
      why = want.ok ? "Rust refused: " + msg : "C++ refused: " + want.error;
      return false;
    }
    ++c.refusals;
    if (msg != want.error || got.status != want.status) {
      why = "refusal: C++ [" + want.error + "] Rust [" + msg + "]";
      return false;
    }
    return true;
  }
  const tdageom::AlphaFiltration& f = want.f;
  if (got.dimension != f.dimension) {
    why = "dimension";
    return false;
  }
  for (int d = 0; d < 4; ++d) {
    const std::size_t ns = f.simplices[d].size(), nv = f.values[d].size(), nf = f.facets[d].size();
    if (got.simplices_len[d] != ns || got.values_len[d] != nv || got.facets_len[d] != nf) {
      why = "lengths in dimension " + std::to_string(d);
      return false;
    }
    for (std::size_t k = 0; k < ns; ++k)
      if (got.simplices[d][k] != std::uint32_t(f.simplices[d][k])) {
        why = "simplices in dimension " + std::to_string(d);
        return false;
      }
    for (std::size_t k = 0; k < nf; ++k)
      if (got.facets[d][k] != f.facets[d][k]) {
        why = "facets in dimension " + std::to_string(d);
        return false;
      }
    for (std::size_t k = 0; k < nv; ++k)
      if (!same(got.values[d][k], f.values[d][k])) {
        char b[160];
        std::snprintf(b, sizeof b, "value %zu of dimension %d: C++ %.17g Rust %.17g", k, d, f.values[d][k],
                      got.values[d][k]);
        why = b;
        return false;
      }
    c.simplices += nv;
  }
  for (int d = 0; d < 5; ++d)
    if (got.base[d] != want.o.base[d]) {
      why = "bases";
      return false;
    }
  if (got.order_len != want.o.order.size() || got.rank_len != want.o.rank.size() ||
      !std::equal(want.o.order.begin(), want.o.order.end(), got.order) ||
      !std::equal(want.o.rank.begin(), want.o.rank.end(), got.rank)) {
    why = "order";
    return false;
  }
  if (counters && (got.repairs != want.repairs || got.merged_points != want.merged)) {
    why = "counters: repairs " + std::to_string(want.repairs) + "/" + std::to_string(got.repairs) + ", merged " +
          std::to_string(want.merged) + "/" + std::to_string(got.merged_points);
    return false;
  }
  return true;
}

/// The oracle's diagram (C++ reducer on AlphaOrderedView) against the Rust
/// pipeline's, pair by pair.
bool compare_pairs(const Oracle& want, const std::vector<double>& points, std::uint32_t dim, double max_value,
                   int max_dim, int field, Count& c, std::string& why) {
  if (!want.ok || want.o.order.empty()) return true;
  std::vector<tdageom::DiagramPair> dg =
      tdageom::persistence_diagram(tdageom::AlphaOrderedView(want.f, want.o), field);
  TdaResult r = tda_probe_bulk_pairs(points.data(), points.size(), dim, max_value, max_dim, field);
  bool ok = r.status == 0 && r.len == 3 * dg.size();
  for (std::size_t k = 0; ok && k < dg.size(); ++k) {
    ok = r.data[3 * k] == double(dg[k].dimension) && same(r.data[3 * k + 1], dg[k].birth) &&
         same(r.data[3 * k + 2], dg[k].death);
  }
  if (!ok) {
    why = r.status ? "Rust pairs refused: " + std::string(r.error, r.error_len)
                   : "pairs: C++ " + std::to_string(dg.size()) + ", Rust " + std::to_string(r.len / 3);
  }
  c.pairs += dg.size();
  tda_result_free(&r);
  return ok;
}

/// With TDA_DIFF_RANKDUMP=<file>: append "family dim cpp_dim rust_dim n coords..." for
/// inputs whose filtration dimension differs (development aid for rank changes).
void rank_dump(const char* family, int dim, const Oracle& want, const TdaProbeBulk& got, const std::vector<double>& p) {
  const char* path = std::getenv("TDA_DIFF_RANKDUMP");
  if (!path) return;
  std::FILE* f = std::fopen(path, "a");
  if (!f) return;
  std::fprintf(f, "%s %d %d %d %d %zu", family, dim, want.ok ? want.f.dimension : -9, got.status == 0 ? got.dimension : -9,
               want.ok ? 1 : 0, p.size());
  for (const double x : p) std::fprintf(f, " %.17g", x);
  std::fprintf(f, "\n");
  std::fclose(f);
}

/// The deliberate change of 2026-10-16 (CHANGELOG, "rank far from the
/// origin"): the C++ measured the affine rank about the rounded centroid and,
/// far from the origin, could overestimate it; the Rust measures it about a
/// point where that rounding matters. Where the two differ, the Rust's rank
/// (the filtration's top dimension) must be the exact rank of the points and
/// the C++'s higher (or the C++ refused with its "(unexpected)" error); the
/// Rust may refuse only for a reason the C++ checks after the triangulation
/// (the cutoff).
bool rank_fix(const Oracle& want, const TdaProbeBulk& got, const std::vector<double>& rows4) {
  const int exact = int(tda_probe_exact_rank(rows4.data(), rows4.size()));
  const bool cpp_unexpected = !want.ok && want.error.find("(unexpected)") != std::string::npos;
  if (got.status != 0) {
    const std::string msg(got.error, got.error_len);
    return cpp_unexpected && msg.find("max_radius must be positive") != std::string::npos;
  }
  const int rust_rank = got.dimension;
  if (rust_rank != exact) return false;
  return cpp_unexpected || (want.ok && want.f.dimension > exact);
}

/// `[x, y, z, 0]` rows of `dim`-dimensional points.
std::vector<double> rows_of(const std::vector<double>& p, int dim) {
  const std::size_t n = p.size() / std::size_t(dim);
  std::vector<double> r(4 * n, 0.0);
  for (std::size_t i = 0; i < n; ++i)
    for (int d = 0; d < dim; ++d) r[4 * i + std::size_t(d)] = p[i * std::size_t(dim) + std::size_t(d)];
  return r;
}

// ---- inputs -----------------------------------------------------------------

std::vector<double> uniform(Rng& u, std::size_t n, int dim, double s = 1, double off = 0) {
  std::vector<double> p(n * std::size_t(dim));
  for (auto& x : p) x = off + s * u();
  return p;
}

/// [x, y, z, w] rows from 3D points and weights.
std::vector<double> rows(const std::vector<double>& p, const std::vector<double>& w) {
  const std::size_t n = p.size() / 3;
  std::vector<double> c(4 * n);
  for (std::size_t i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) c[4 * i + std::size_t(d)] = p[3 * i + std::size_t(d)];
    c[4 * i + 3] = w.empty() ? 0.0 : w[i];
  }
  return c;
}

/// n distinct random sites of the side^dim integer lattice, spacing `step`.
std::vector<double> lattice(Rng& u, int side, int dim, std::size_t n, double step = 1) {
  std::size_t cells = 1;
  for (int d = 0; d < dim; ++d) cells *= std::size_t(side);
  std::vector<std::size_t> id(cells);
  for (std::size_t i = 0; i < cells; ++i) id[i] = i;
  for (std::size_t i = cells; i > 1; --i) std::swap(id[i - 1], id[u.below(i)]);
  n = std::min(n, cells);
  std::vector<double> p;
  for (std::size_t k = 0; k < n; ++k) {
    std::size_t q = id[k];
    for (int d = 0; d < dim; ++d) {
      p.push_back(step * double(q % std::size_t(side)));
      q /= std::size_t(side);
    }
  }
  return p;
}

/// Points of a plane in 3D (rank 2), random or on a grid.
std::vector<double> plane(Rng& u, std::size_t n, bool grid) {
  const double o[3] = {0.3, -0.2, 0.5}, a[3] = {0.6, 0.48, 0}, b[3] = {-0.36, 0.48, 0.8};
  std::vector<double> p;
  const std::size_t side = std::size_t(std::ceil(std::sqrt(double(n))));
  for (std::size_t i = 0; i < n; ++i) {
    const double s = grid ? double(i % side) : u(), t = grid ? double(i / side) : u();
    for (int d = 0; d < 3; ++d) p.push_back(o[d] + s * a[d] + t * b[d]);
  }
  return p;
}

/// Points of a line in `dim` dimensions (rank 1), random or at integer parameters.
std::vector<double> line(Rng& u, std::size_t n, int dim, bool integer) {
  const double o[3] = {0.1, 0.2, -0.3}, a[3] = {0.48, 0.6, 0.64};
  std::vector<double> p;
  for (std::size_t i = 0; i < n; ++i) {
    const double t = integer ? std::floor(u() * 8) : u();
    for (int d = 0; d < dim; ++d) p.push_back(o[d] + t * a[d]);
  }
  return p;
}

/// Points on the unit sphere up to rounding (rational parametrization).
std::vector<double> sphere(std::size_t m) {
  std::vector<double> p;
  for (std::size_t i = 0; i < m; ++i) {
    const double uu = double((i * 37) % 101) / 25 - 2, vv = double((i * 59) % 103) / 26 - 2;
    const double s = uu * uu + vv * vv + 1;
    p.push_back(2 * uu / s);
    p.push_back(2 * vv / s);
    p.push_back((uu * uu + vv * vv - 1) / s);
  }
  return p;
}

/// `p` with `copies` repeats of random points appended.
std::vector<double> with_copies(Rng& u, std::vector<double> p, int dim, std::size_t copies) {
  const std::size_t n = p.size() / std::size_t(dim);
  for (std::size_t k = 0; k < copies && n > 0; ++k) {
    const std::size_t i = u.below(n);
    for (int d = 0; d < dim; ++d) p.push_back(p[i * std::size_t(dim) + std::size_t(d)]);
  }
  return p;
}

// ---- A: weighted alpha ------------------------------------------------------

Oracle alpha_oracle(const std::vector<double>& coords, double max_value) {
  Oracle o;
  try {
    o.f = tdageom::weighted_alpha_filtration_3d(coords);
    o.o = tdageom::filtration_order(o.f, max_value);
    o.ok = true;
  } catch (const std::exception& e) {
    o.error = e.what();
    o.status = status_of(e);
  }
  return o;
}

constexpr int kAlphaKinds = 18;

/// Input `trial` of kind `kind`: coordinates [x, y, z, w] and a cutoff.
std::vector<double> alpha_input(Rng& u, int kind, double& max_value) {
  const double inf = std::numeric_limits<double>::infinity();
  const std::size_t n = 1 + u.below(u() < 0.2 ? 6 : 200);
  std::vector<double> w;
  const auto weights = [&](std::size_t m, double wmax) {
    w.assign(m, 0);
    for (auto& x : w) x = wmax * u();
  };
  std::vector<double> p;
  switch (kind) {
    case 0: p = uniform(u, n, 3); break;
    case 1: p = uniform(u, n, 3); weights(n, std::pow(10.0, -3.0 + 3 * u())); break;
    case 2: {  // lattice subsets, maybe quarter weights
      p = lattice(u, 2 + int(u.below(5)), 3, 4 + u.below(120));
      if (u() < 0.5) {
        weights(p.size() / 3, 1);
        for (auto& x : w) x = std::floor(4 * x) / 4;
      }
      break;
    }
    case 3: {  // fcc and bcc pieces
      const int k = 2 + int(u.below(4));
      for (int x = 0; x < k; ++x)
        for (int y = 0; y < k; ++y)
          for (int z = 0; z < k; ++z) {
            if (u() < 0.5 && (x + y + z) % 2) continue;
            p.insert(p.end(), {double(x), double(y), double(z)});
            if (x + 1 < k && y + 1 < k && z + 1 < k && u() < 0.3) p.insert(p.end(), {x + 0.5, y + 0.5, z + 0.5});
          }
      break;
    }
    case 4: {  // repeated positions: equal, heavier or lighter copies
      p = with_copies(u, uniform(u, n, 3), 3, 1 + u.below(12));
      const int mode = int(u.below(3));
      w.assign(p.size() / 3, 0);
      for (std::size_t i = 0; i < w.size(); ++i) w[i] = mode == 0 ? 0 : 0.01 * std::floor(3 * u());
      break;
    }
    case 5: p = plane(u, 3 + n / 2, false); if (u() < 0.5) weights(p.size() / 3, 0.02); break;
    case 6: p = plane(u, 4 + u.below(60), true); if (u() < 0.3) weights(p.size() / 3, 0.1); break;
    case 7: {  // collinear: random, integer with repeats, weighted
      p = line(u, 2 + n / 3, 3, u() < 0.5);
      const int mode = int(u.below(3));
      if (mode == 1) weights(p.size() / 3, 0.05);
      if (mode == 2) {  // equal weights at repeated positions: the 1D tie
        weights(p.size() / 3, 1);
        for (auto& x : w) x = std::floor(2 * x) / 4;
      }
      break;
    }
    case 8: {  // coincident (rank 0)
      const std::size_t m = 1 + u.below(8);
      for (std::size_t i = 0; i < m; ++i) p.insert(p.end(), {0.25, -1.0, 3.0});
      if (u() < 0.7) {
        weights(m, 1);
        for (auto& x : w) x = std::floor(4 * x) / 4;
      }
      break;
    }
    case 9: {  // extreme scales, near overflow
      static const double scales[] = {1e-150, 1e-60, 1e60, 1e150, 3e153, 1e154, 1e155, 1e200};
      const double s = scales[u.below(8)];
      p = uniform(u, 4 + u.below(40), 3, s);
      if (u() < 0.3) weights(p.size() / 3, s * s);
      break;
    }
    case 10: p = uniform(u, n, 3, 1, 1e6 * std::floor(1 + 99 * u())); if (u() < 0.5) weights(n, 1e-3); break;
    case 11: {  // near-degenerate: jittered grid, thin slab, nearly coplanar
      const int mode = int(u.below(3));
      const double eps = std::pow(10.0, -14.0 + 6 * u());
      if (mode == 0) {
        p = lattice(u, 3 + int(u.below(3)), 3, 200);
        for (auto& x : p) x += (u() - 0.5) * eps;
      } else if (mode == 1) {
        p = uniform(u, n + 4, 3);
        for (std::size_t i = 2; i < p.size(); i += 3) p[i] *= eps;
      } else {
        p = plane(u, 10 + n / 4, false);
        for (auto& x : p) x += (u() - 0.5) * eps;
      }
      break;
    }
    case 12: p = sphere(4 + u.below(150)); break;
    case 13: {  // non-finite weights or coordinates (the module's own entry points)
      p = uniform(u, 3 + u.below(20), 3);
      weights(p.size() / 3, 0.01);
      const double bad[] = {std::nan(""), inf, -inf};
      if (u() < 0.5) {
        w[u.below(w.size())] = bad[u.below(2)];
      } else {
        p[u.below(p.size())] = bad[u.below(3)];
      }
      break;
    }
    case 14: {  // a dominant weight hides most sites
      p = uniform(u, 10 + n / 2, 3);
      weights(p.size() / 3, 0.01);
      w[u.below(w.size())] = 0.5 + 2 * u();
      break;
    }
    case 16: {  // cospherical in exact arithmetic, not in double: decimal lattices off the origin
      static const double steps[] = {0.1, 0.3, 0.7, 1.1};
      const double step = steps[u.below(4)], off = 0.37 + 10 * std::floor(10 * u());
      p = lattice(u, 2 + int(u.below(4)), 3, 8 + u.below(60), step);
      for (auto& x : p) x += off;
      if (u() < 0.4) {
        weights(p.size() / 3, 1);
        for (auto& x : w) x = step * step * std::floor(4 * x) / 8;
      }
      break;
    }
    case 17: {  // one site far heavier than the cloud is wide: W = c * 4^k up to 2^1022
      p = lattice(u, 2 + int(u.below(3)), 3, 8 + u.below(56));
      if (u() < 0.5)
        for (auto& x : p) x = x / 8 + 0.25;
      w.assign(p.size() / 3, 0);
      const std::size_t heavy = u.below(w.size());
      p[3 * heavy] += 0.125 * std::floor(8 * u());
      p[3 * heavy + 1] += 0.375;
      w[heavy] = (1 + 3 * u()) * std::ldexp(1.0, 2 * int(32 + u.below(480)));
      break;
    }
    case 15: {  // negative weight (refused)
      p = uniform(u, 2 + u.below(10), 3);
      weights(p.size() / 3, 0.01);
      w[u.below(w.size())] = -0.5 * u() - 1e-300;
      break;
    }
    default: break;
  }
  const double r = u();
  max_value = r < 0.5 ? inf : std::pow(10.0, -4.0 + 4 * r);
  return rows(p, w);
}

TEST(A_weighted_alpha_filtrations_are_the_oracles) {
  Count c;
  Rng u(0xa1fa5eedull);
  const int trials = 400 * scale();
  for (int t = 0; t < trials; ++t) {
    const int kind = t % kAlphaKinds;
    double max_value = 0;
    const std::vector<double> coords = alpha_input(u, kind, max_value);
    const Oracle want = alpha_oracle(coords, max_value);
    TdaProbeBulk got = tda_probe_alpha(coords.data(), coords.size(), max_value);
    std::string why;
    bool ok = compare(want, got, false, c, why);
    if (!ok) rank_dump("alpha", 4, want, got, coords);
    if (!ok && rank_fix(want, got, coords)) {
      ok = true;
      ++c.rank_fixed;
    }
    if (!ok && std::getenv("TDA_DIFF_DUMP")) {
      std::printf("    input (max %.17g):", max_value);
      for (double x : coords) std::printf(" %.17g", x);
      std::printf("\n    C++ vertices:");
      for (int v : want.f.simplices[0]) std::printf(" %d", v);
      std::printf("\n    Rust vertices:");
      for (std::size_t k = 0; k < got.simplices_len[0]; ++k) std::printf(" %u", got.simplices[0][k]);
      std::printf("\n    C++ edges:");
      for (int v : want.f.simplices[1]) std::printf(" %d", v);
      std::printf("\n    Rust edges:");
      for (std::size_t k = 0; k < got.simplices_len[1]; ++k) std::printf(" %u", got.simplices[1][k]);
      std::printf("\n");
    }
    tda_probe_bulk_free(&got);
    c.add(ok, "A kind " + std::to_string(kind) + ": " + why);
  }
  c.print("A weighted alpha");
  CHECK(c.differing == 0);
}

// ---- B: Delaunay–Čech -------------------------------------------------------

Oracle dcech_oracle(const std::vector<double>& points, int dim, double max_radius, int max_dim) {
  Oracle o;
  try {
    const tdageom::DelaunayCechFiltration dc = tdageom::delaunay_cech_filtration(points, dim);
    o.f = dc.filtration;
    o.repairs = dc.repairs;
    o.merged = dc.merged_points;
    o.o = tdageom::delaunay_cech_order(o.f, max_radius, max_dim);
    o.ok = true;
  } catch (const std::exception& e) {
    o.error = e.what();
    o.status = status_of(e);
  }
  return o;
}

constexpr int kDcechKinds = 11;

std::vector<double> dcech_input(Rng& u, int kind, int dim, double& max_radius, int& max_dim) {
  const double inf = std::numeric_limits<double>::infinity();
  const std::size_t n = 1 + u.below(u() < 0.2 ? 6 : 250);
  std::vector<double> p;
  switch (kind) {
    case 0: p = uniform(u, n, dim); break;
    case 1: p = lattice(u, 2 + int(u.below(dim == 1 ? 30 : dim == 2 ? 10 : 5)), dim, 2 + u.below(150), u() < 0.5 ? 1 : 0.1); break;
    case 2: p = with_copies(u, uniform(u, n, dim), dim, 1 + u.below(20)); break;
    case 3: p = line(u, 2 + n / 3, dim, u() < 0.5); break;
    case 4: {  // coplanar in 3D, or a 2D grid
      if (dim == 3) {
        p = plane(u, 3 + n / 2, u() < 0.5);
      } else {
        p = lattice(u, 8, dim, 2 + u.below(60), 0.125);
      }
      break;
    }
    case 5: {  // all equal
      const std::size_t m = 1 + u.below(6);
      for (std::size_t i = 0; i < m; ++i)
        for (int d = 0; d < dim; ++d) p.push_back(0.5 + d);
      break;
    }
    case 6: {  // extreme scales, near overflow
      static const double scales[] = {1e-150, 1e-60, 1e60, 1e150, 1e154, 1.3e154, 2e154, 1e200};
      p = uniform(u, 2 + u.below(30), dim, scales[u.below(8)]);
      break;
    }
    case 7: p = uniform(u, n, dim, 1, 1e6 * std::floor(1 + 99 * u())); break;
    case 8: {  // near-degenerate: jittered lattice
      p = lattice(u, 4, dim, 60);
      const double eps = std::pow(10.0, -14.0 + 6 * u());
      for (auto& x : p) x += (u() - 0.5) * eps;
      break;
    }
    case 10: {  // decimal lattices off the origin: ties that rounding decides
      static const double steps[] = {0.1, 0.3, 0.7};
      p = lattice(u, 3 + int(u.below(dim == 1 ? 20 : 5)), dim, 6 + u.below(80), steps[u.below(3)]);
      const double off = 0.37 + 10 * std::floor(10 * u());
      for (auto& x : p) x += off;
      break;
    }
    default: {
      if (dim == 3) {
        p = sphere(4 + u.below(100));
      } else {
        p = uniform(u, n, dim);
        if (!p.empty()) p[u.below(p.size())] = u() < 0.5 ? std::nan("") : inf;  // refused
      }
      break;
    }
  }
  const double r = u();
  max_radius = r < 0.4 ? inf : r < 0.45 ? 0.0 : std::pow(10.0, -3.0 + 3 * r);
  max_dim = r < 0.6 ? 3 : int(u.below(6)) - (u() < 0.1 ? 1 : 0);
  return p;
}

TEST(B_delaunay_cech_filtrations_are_the_oracles) {
  Count c;
  Rng u(0xdcec4ull);
  const int trials = 400 * scale();
  for (int t = 0; t < trials; ++t) {
    const int dim = 1 + t % 3;
    const int kind = (t / 3) % kDcechKinds;
    double max_radius = 0;
    int max_dim = 3;
    const std::vector<double> p = dcech_input(u, kind, dim, max_radius, max_dim);
    const Oracle want = dcech_oracle(p, dim, max_radius, max_dim);
    TdaProbeBulk got = tda_probe_delaunay_cech(p.data(), p.size(), std::uint32_t(dim), max_radius, max_dim);
    std::string why;
    bool ok = compare(want, got, true, c, why);
    if (!ok) rank_dump("dcech", dim, want, got, p);
    if (!ok && rank_fix(want, got, rows_of(p, dim))) {
      ok = true;
      ++c.rank_fixed;
    }
    tda_probe_bulk_free(&got);
    c.add(ok, "B d" + std::to_string(dim) + " kind " + std::to_string(kind) + ": " + why);
  }
  c.print("B Delaunay–Čech");
  CHECK(c.differing == 0);
}

// ---- C: end to end ----------------------------------------------------------

TEST(C_diagrams_are_the_oracle_reducers_on_the_oracle_complexes) {
  Count c;
  Rng u(0xe2e0ull);
  const int trials = 120 * scale();
  for (int t = 0; t < trials; ++t) {
    const int field = t % 3 == 2 ? 3 : 2;
    std::string why;
    if (t % 2 == 0) {
      const int kind = (t / 2) % kAlphaKinds;
      double max_value = 0;
      const std::vector<double> coords = alpha_input(u, kind, max_value);
      const Oracle want = alpha_oracle(coords, max_value);
      TdaProbeBulk got = tda_probe_alpha(coords.data(), coords.size(), max_value);
      const bool rank_changed = want.ok && got.status == 0 && got.dimension != want.f.dimension;
      bool ok;
      if (rank_changed) {
        ok = rank_fix(want, got, coords);
        if (ok) ++c.rank_fixed;
      } else {
        ok = compare_pairs(want, coords, 0, max_value, 3, field, c, why);
      }
      tda_probe_bulk_free(&got);
      c.add(ok, "C alpha kind " + std::to_string(kind) + ": " + why);
    } else {
      const int dim = 1 + (t / 2) % 3;
      const int kind = (t / 6) % kDcechKinds;
      double max_radius = 0;
      int max_dim = 3;
      std::vector<double> p = dcech_input(u, kind, dim, max_radius, max_dim);
      if (!(max_radius > 0)) max_radius = std::numeric_limits<double>::infinity();
      if (max_dim < 0) max_dim = 3;
      const Oracle want = dcech_oracle(p, dim, max_radius, max_dim);
      TdaProbeBulk got = tda_probe_delaunay_cech(p.data(), p.size(), std::uint32_t(dim), max_radius, max_dim);
      const bool rank_changed = want.ok && got.status == 0 && got.dimension != want.f.dimension;
      bool ok;
      if (rank_changed) {
        ok = rank_fix(want, got, rows_of(p, dim));
        if (ok) ++c.rank_fixed;
      } else {
        ok = compare_pairs(want, p, std::uint32_t(dim), max_radius, max_dim, field, c, why);
      }
      tda_probe_bulk_free(&got);
      c.add(ok, "C dcech d" + std::to_string(dim) + " kind " + std::to_string(kind) + ": " + why);
    }
  }
  c.print("C diagrams");
  CHECK(c.differing == 0);
}

}  // namespace
