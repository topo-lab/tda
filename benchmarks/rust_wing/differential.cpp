// Native differential and timing harness for the Rust wing builder
// (rust/tda-core/src/wing, through the C ABI of rust/tda-core-c/src/wing.rs,
// linked as a static library) against the C++ it replaced: the header
// test/native/wing_complex.hpp (until 2026-10-15 src/geom/wing_complex.hpp)
// and, below, the module glue that called it (buildWing and
// computeWingGeometry of src/persistent_cohomology.cpp at 0bd86e33, copied
// verbatim apart from returning the edges and the record). The C++ edges go
// through the Rust core's flag builder, as they did in the module, so the
// complexes compared are what the API returned before and after.
//
// The header's std::sin and std::cos are redirected to the libm crate's (the
// probes tda_probe_libm_sin/cos): the module linked musl's, which the libm
// crate ports, while a native C++ build would otherwise take the platform's
// (Apple's differ from musl's in about 3% of values; report 03, Spike 3).
//
//   benchmarks/rust_wing/run.sh [cases] [rounds]   # builds, then both modes
//   build/differential check [cases] [seed]        # agreement (default 100000)
//   build/differential time [rounds]               # alternating-round timings
//   build/differential record <cases> <seed> <file> # the C++'s outputs, hashed,
//                                                     for test/fixtures/wing_rust/differential.txt
//
// check: `cases` random calls in categories (uniform clouds, noisy circles,
// integer grids with tied distances, duplicates, collinear and near-collinear
// points, 1e-150 and 1e150 scales, clouds translated by 1e6, pairs of points
// 1e-16 to 1e-8 apart), with estimated
// (k = 2..9) or supplied normals (random lengths 0.6..1.9, radial, axis
// aligned, and now and then a zero, NaN or overlong one), q and theta on the
// API's grids and at random (now and then outside their ranges), every
// simplex-dimension cap 0..3, maxEps infinite, finite, exactly one of the
// births (a tenth of the calls) or invalid; each call is
// made to wingComplex's builder and to wings' geometry. Everything must be
// identical: every double as a bit pattern, every id, every order, every
// refusal class and message.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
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
struct TdaComplex;
struct TdaComplexResult {
  TdaComplex* complex;
  char* error;
  std::size_t error_len;
  std::uint32_t status;
};
struct TdaComplexView {
  std::size_t len;
  const std::uint8_t* dims;
  const double* values;
  const std::uint32_t* offsets;
  const std::int32_t* vertices;
  const std::uint32_t* facets;
};
void tda_result_free(TdaResult* result);
void tda_error_free(char* error, std::size_t error_len);
TdaComplexResult tda_complex_flag_edges(std::uint32_t n, const std::uint32_t* u, const std::uint32_t* v,
                                        const double* w, std::size_t m, std::uint32_t max_dim);
TdaResult tda_complex_prepare(TdaComplex* complex, std::uint32_t vertices, std::uint32_t facets);
TdaComplexView tda_complex_view(const TdaComplex* complex);
void tda_complex_free(TdaComplex* complex);
TdaComplexResult tda_wing_complex(const double* points, std::size_t len, double q, double theta,
                                  const double* normals_or_k, std::size_t normals_len,
                                  std::int32_t max_simplex_dim, double max_eps);
TdaResult tda_wing_geometry(const double* points, std::size_t len, double q, double theta,
                            const double* normals_or_k, std::size_t normals_len);
double tda_probe_libm_sin(double x);
double tda_probe_libm_cos(double x);
}

namespace std {
inline double tdadiff_sin(double x) { return tda_probe_libm_sin(x); }
inline double tdadiff_cos(double x) { return tda_probe_libm_cos(x); }
}  // namespace std

#define sin tdadiff_sin
#define cos tdadiff_cos
#include "../../test/native/wing_complex.hpp"
#undef sin
#undef cos

namespace {

// ---- the oracle: the module glue at 0bd86e33 ---------------------------------

struct OldOut {
  std::string error;  // "" on success, else "<class> <message>"
  std::vector<std::uint32_t> u, v;
  std::vector<double> w;
  int n = 0;
  int max_dim = 0;
};

OldOut buildWingOld(const std::vector<double>& points2d, double q, double theta,
                    const std::vector<double>& normals_or_k, int max_simplex_dimension, double max_eps) {
  OldOut out;
  try {
    if (points2d.size() % 2 != 0) {
      throw std::invalid_argument("Wing complex is 2D only: points2d length must be even, got " +
                                  std::to_string(points2d.size()));
    }
    for (double c : points2d) {
      if (!std::isfinite(c)) {
        throw std::invalid_argument("Wing complex: points2d coordinates must be finite");
      }
    }
    const int num_points = static_cast<int>(points2d.size() / 2);
    if (num_points < 2) {
      throw std::invalid_argument("Need at least 2 points for wing complex, got " + std::to_string(num_points));
    }
    if (max_simplex_dimension < 0) {
      throw std::invalid_argument("max_simplex_dimension must be non-negative, got " +
                                  std::to_string(max_simplex_dimension));
    }
    if (!(max_eps > 0.0)) {
      throw std::invalid_argument("max_eps must be positive");
    }
    const auto verts = tdageom::resolve_wing_vertices(points2d, normals_or_k);
    const auto edges = tdageom::wing_edge_births(verts, q, theta, max_eps);
    if (max_simplex_dimension >= 1) {
      for (const auto& e : edges) {
        out.u.push_back(static_cast<std::uint32_t>(e.i));
        out.v.push_back(static_cast<std::uint32_t>(e.j));
        out.w.push_back(e.birth);
      }
    }
    out.n = num_points;
    out.max_dim = max_simplex_dimension;
  } catch (const std::invalid_argument& e) {
    out.error = std::string("RangeError ") + e.what();
  }
  return out;
}

std::string geometryOld(const std::vector<double>& points2d, double q, double theta,
                        const std::vector<double>& normals_or_k, std::vector<double>& out) {
  try {
    if (points2d.size() % 2 != 0) {
      throw std::invalid_argument("Wing complex is 2D only: points2d length must be even, got " +
                                  std::to_string(points2d.size()));
    }
    for (double c : points2d) {
      if (!std::isfinite(c)) {
        throw std::invalid_argument("Wing complex: points2d coordinates must be finite");
      }
    }
    const int num_points = static_cast<int>(points2d.size() / 2);
    if (num_points < 2) {
      throw std::invalid_argument("Need at least 2 points for wing complex, got " + std::to_string(num_points));
    }
    const auto wings = tdageom::wing_geometry(points2d, q, theta, normals_or_k);
    out.reserve(wings.size() * 19);
    for (const auto& wing : wings) {
      out.push_back(wing.normal.x);
      out.push_back(wing.normal.y);
      out.push_back(wing.normal.nx);
      out.push_back(wing.normal.ny);
      out.push_back(static_cast<double>(wing.normal.source));
      out.push_back(wing.normal.curvature_radius);
      out.push_back(wing.normal.neighborhood_scale);
      for (const auto& offset : wing.outline) {
        out.push_back(offset[0]);
        out.push_back(offset[1]);
      }
    }
  } catch (const std::invalid_argument& e) {
    return std::string("RangeError ") + e.what();
  }
  return "";
}

// ---- complexes as plain data ---------------------------------------------------

struct Flat {
  std::string error;
  std::vector<std::uint8_t> dims;
  std::vector<std::uint64_t> values;  // bits
  std::vector<std::uint32_t> offsets;
  std::vector<std::int32_t> vertices;
  bool operator==(const Flat& o) const {
    return error == o.error && dims == o.dims && values == o.values && offsets == o.offsets &&
           vertices == o.vertices;
  }
};

std::uint64_t bits(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, 8);
  return b;
}

const char* class_of(std::uint32_t status) { return status == 1 ? "RangeError" : "Error"; }

Flat flat_of(TdaComplexResult r) {
  Flat f;
  if (r.status != 0) {
    f.error = std::string(class_of(r.status)) + " " + std::string(r.error, r.error_len);
    tda_error_free(r.error, r.error_len);
    return f;
  }
  TdaResult p = tda_complex_prepare(r.complex, 1, 0);
  tda_result_free(&p);
  const TdaComplexView v = tda_complex_view(r.complex);
  f.dims.assign(v.dims, v.dims + v.len);
  for (std::size_t i = 0; i < v.len; ++i) f.values.push_back(bits(v.values[i]));
  f.offsets.assign(v.offsets, v.offsets + v.len + 1);
  f.vertices.assign(v.vertices, v.vertices + v.offsets[v.len]);
  tda_complex_free(r.complex);
  return f;
}

Flat cpp_complex(const std::vector<double>& p, double q, double t, const std::vector<double>& nk, int dim,
                 double eps) {
  const OldOut o = buildWingOld(p, q, t, nk, dim, eps);
  if (!o.error.empty()) {
    Flat f;
    f.error = o.error;
    return f;
  }
  return flat_of(tda_complex_flag_edges(static_cast<std::uint32_t>(o.n), o.u.data(), o.v.data(), o.w.data(),
                                        o.w.size(), static_cast<std::uint32_t>(o.max_dim)));
}

Flat rust_complex(const std::vector<double>& p, double q, double t, const std::vector<double>& nk, int dim,
                  double eps) {
  return flat_of(tda_wing_complex(p.data(), p.size(), q, t, nk.data(), nk.size(), dim, eps));
}

struct Geo {
  std::string error;
  std::vector<std::uint64_t> values;
  bool operator==(const Geo& o) const { return error == o.error && values == o.values; }
};

Geo cpp_geometry(const std::vector<double>& p, double q, double t, const std::vector<double>& nk) {
  Geo g;
  std::vector<double> out;
  g.error = geometryOld(p, q, t, nk, out);
  if (g.error.empty()) {
    for (double x : out) g.values.push_back(bits(x));
  }
  return g;
}

Geo rust_geometry(const std::vector<double>& p, double q, double t, const std::vector<double>& nk) {
  Geo g;
  TdaResult r = tda_wing_geometry(p.data(), p.size(), q, t, nk.data(), nk.size());
  if (r.status != 0) {
    g.error = std::string(class_of(r.status)) + " " + std::string(r.error, r.error_len);
  } else {
    for (std::size_t i = 0; i < r.len; ++i) g.values.push_back(bits(r.data[i]));
  }
  tda_result_free(&r);
  return g;
}

// ---- inputs ------------------------------------------------------------------

constexpr double kPi = 3.14159265358979323846;
const double kQs[] = {0.0, 0.2, 1.0 / 3.0, 0.5, 1.0};
const double kThetas[] = {kPi / 2, kPi / 3, kPi / 4, 0.3};
const char* const kCategories[] = {"uniform", "circle", "grid", "duplicates", "collinear",
                                   "nearline", "tiny",   "huge", "far",        "neardup"};
constexpr int kNumCategories = 10;

struct Input {
  int category = 0;
  std::vector<double> points;
  std::vector<double> normals_or_k;
  double q = 0, theta = 0, eps = 0;
  int dim = 0;
  bool eps_at_birth = false;  // set maxEps to one of the births, exactly
};

Input make_input(std::mt19937_64& rng) {
  std::uniform_real_distribution<double> u01(0.0, 1.0);
  auto uni = [&](double lo, double hi) { return lo + (hi - lo) * u01(rng); };
  auto below = [&](int n) { return static_cast<int>(rng() % static_cast<std::uint64_t>(n)); };
  Input in;
  in.category = below(kNumCategories);
  // Mostly small clouds, now and then up to 60 points.
  int n = below(8) == 0 ? 2 + below(59) : 2 + below(20);
  auto& p = in.points;
  switch (in.category) {
    case 0:  // uniform, random scale
    case 6:  // tiny
    case 7:  // huge
    case 8: {  // far
      const double scale = in.category == 6 ? 1e-150 : in.category == 7 ? 1e150 : std::pow(10.0, uni(-3, 3));
      const double shift = in.category == 8 ? 1e6 : 0.0;
      for (int i = 0; i < 2 * n; ++i) p.push_back(shift + scale * uni(-1, 1));
      break;
    }
    case 1: {  // noisy circle (musl's cos and sin through the probes: inputs only)
      const double r = uni(0.5, 3), noise = below(3) == 0 ? 0.0 : std::pow(10.0, uni(-6, -1));
      for (int i = 0; i < n; ++i) {
        const double a = 2 * kPi * i / n;
        p.push_back(r * tda_probe_libm_cos(a) + noise * uni(-1, 1));
        p.push_back(r * tda_probe_libm_sin(a) + noise * uni(-1, 1));
      }
      break;
    }
    case 2: {  // integer grid points (tied distances), maybe repeated
      const int side = 2 + below(5);
      for (int i = 0; i < n; ++i) {
        p.push_back(below(side));
        p.push_back(below(side));
      }
      break;
    }
    case 3: {  // duplicates
      for (int i = 0; i < n; ++i) {
        if (i > 0 && below(3) == 0) {
          const int j = below(i);
          p.push_back(p[2 * j]);
          p.push_back(p[2 * j + 1]);
        } else {
          p.push_back(uni(-1, 1));
          p.push_back(uni(-1, 1));
        }
      }
      break;
    }
    case 4: {  // collinear, on an axis or a diagonal
      const int kind = below(3);
      for (int i = 0; i < n; ++i) {
        const double s = below(2) ? i * 0.5 : uni(-2, 2);
        p.push_back(kind == 1 ? 0.0 : s);
        p.push_back(kind == 0 ? 0.0 : s);
      }
      break;
    }
    case 9: {  // near-duplicates: pairs 1e-16..1e-8 apart (the 1e-14 coincidence threshold)
      for (int i = 0; i < n; ++i) {
        if (i % 2 == 1) {
          p.push_back(p[2 * (i - 1)] + std::pow(10.0, uni(-16, -8)) * uni(-1, 1));
          p.push_back(p[2 * (i - 1) + 1] + std::pow(10.0, uni(-16, -8)) * uni(-1, 1));
        } else {
          p.push_back(uni(-1, 1));
          p.push_back(uni(-1, 1));
        }
      }
      break;
    }
    case 5: {  // near-collinear
      const double jitter = std::pow(10.0, uni(-16, -4));
      for (int i = 0; i < n; ++i) {
        p.push_back(i * 0.5);
        p.push_back(jitter * uni(-1, 1));
      }
      break;
    }
  }
  // Normals: k, or supplied.
  const int mode = below(10);
  if (mode < 5) {
    in.normals_or_k = {static_cast<double>(2 + below(8))};
  } else if (mode == 5 && below(4) == 0) {
    in.normals_or_k = {below(2) ? 2.5 : 1.0};  // refused k
  } else {
    for (int i = 0; i < n; ++i) {
      double nx, ny;
      if (mode == 6) {  // radial
        const double x = p[2 * i], y = p[2 * i + 1];
        const double r = std::sqrt(x * x + y * y);
        nx = r > 0 ? x / r : 1;
        ny = r > 0 ? y / r : 0;
      } else if (mode == 7) {  // axis aligned
        const int a = below(4);
        nx = a == 0 ? 1 : a == 1 ? -1 : 0;
        ny = a == 2 ? 1 : a == 3 ? -1 : 0;
      } else {
        const double a = uni(0, 2 * kPi), len = uni(0.6, 1.9);
        nx = len * tda_probe_libm_cos(a);
        ny = len * tda_probe_libm_sin(a);
      }
      in.normals_or_k.push_back(nx);
      in.normals_or_k.push_back(ny);
    }
    if (below(25) == 0) {  // a refused normal
      const int i = below(n), bad = below(3);
      in.normals_or_k[2 * i] = bad == 0 ? 0.0 : bad == 1 ? std::nan("") : 3.0;
      in.normals_or_k[2 * i + 1] = 0.0;
    }
    if (below(60) == 0) in.normals_or_k.pop_back();  // wrong length
  }
  in.q = below(3) == 0 ? u01(rng) : kQs[below(5)];
  in.theta = below(3) == 0 ? uni(1e-3, kPi / 2) : kThetas[below(4)];
  if (below(80) == 0) in.q = below(2) ? 1.5 : -0.1;
  if (below(80) == 0) in.theta = below(2) ? 2.0 : 0.0;
  in.dim = n <= 16 ? below(4) : below(3);
  const int e = below(10);
  in.eps = e < 5 ? std::numeric_limits<double>::infinity()
                 : e < 9 ? std::pow(10.0, uni(-2, 1)) * (in.category == 6 ? 1e-150 : in.category == 7 ? 1e150 : 1)
                         : (below(2) ? 0.0 : std::nan(""));
  in.eps_at_birth = below(10) == 0;
  if (below(100) == 0) in.dim = -1;
  if (below(200) == 0) in.points.pop_back();  // odd length
  if (below(200) == 0) in.points.resize(2);   // one point
  if (below(200) == 0) in.points[0] = std::numeric_limits<double>::infinity();
  return in;
}

int check(long cases, std::uint64_t seed) {
  std::mt19937_64 rng(seed);
  long complexes = 0, geometries = 0, refused = 0, simplices = 0, wings = 0, bad = 0;
  long per_category[kNumCategories] = {};
  long at_birth = 0;
  for (long c = 0; c < cases; ++c) {
    Input in = make_input(rng);
    if (in.eps_at_birth) {
      // A cutoff exactly at a birth of the C++ (the cutoff is inclusive).
      const OldOut all = buildWingOld(in.points, in.q, in.theta, in.normals_or_k, std::max(in.dim, 1),
                                      std::numeric_limits<double>::infinity());
      if (all.error.empty() && !all.w.empty()) {
        in.eps = all.w[static_cast<std::size_t>(rng() % all.w.size())];
        if (in.eps > 0.0) ++at_birth;
      }
    }
    ++per_category[in.category];
    const Flat a = cpp_complex(in.points, in.q, in.theta, in.normals_or_k, in.dim, in.eps);
    const Flat b = rust_complex(in.points, in.q, in.theta, in.normals_or_k, in.dim, in.eps);
    ++complexes;
    if (!(a == b)) {
      if (++bad <= 10) {
        std::printf("DIFF complex case %ld (%s): C++ [%s] %zu simplices, Rust [%s] %zu simplices\n", c,
                    kCategories[in.category], a.error.c_str(), a.values.size(), b.error.c_str(), b.values.size());
      }
    }
    if (!a.error.empty()) ++refused;
    simplices += static_cast<long>(a.values.size());
    const Geo g = cpp_geometry(in.points, in.q, in.theta, in.normals_or_k);
    const Geo h = rust_geometry(in.points, in.q, in.theta, in.normals_or_k);
    ++geometries;
    if (!(g == h)) {
      if (++bad <= 10) {
        std::printf("DIFF geometry case %ld (%s): C++ [%s] Rust [%s]\n", c, kCategories[in.category], g.error.c_str(),
                    h.error.c_str());
      }
    }
    if (!g.error.empty()) ++refused;
    wings += static_cast<long>(g.values.size() / 19);
  }
  std::printf("seed %llu: %ld inputs, %ld complexes (%ld simplices), %ld geometries (%ld wings), %ld refusals; "
              "cutoffs at a birth %ld; differences %ld\n",
              static_cast<unsigned long long>(seed), cases, complexes, simplices, geometries, wings, refused, at_birth,
              bad);
  std::printf("by category:");
  for (int k = 0; k < kNumCategories; ++k) std::printf(" %s %ld", kCategories[k], per_category[k]);
  std::printf("\n");
  return bad == 0 ? 0 : 1;
}

// ---- record: seeded cases with the C++'s outputs, for a replay without it ------

// FNV-1a over bytes, 64 bits.
struct Fnv {
  std::uint64_t h = 1469598103934665603ull;
  void bytes(const void* p, std::size_t n) {
    const auto* b = static_cast<const unsigned char*>(p);
    for (std::size_t i = 0; i < n; ++i) {
      h ^= b[i];
      h *= 1099511628211ull;
    }
  }
  void u64(std::uint64_t x) {
    unsigned char b[8];
    for (int i = 0; i < 8; ++i) b[i] = static_cast<unsigned char>(x >> (8 * i));
    bytes(b, 8);
  }
  void u32(std::uint32_t x) {
    unsigned char b[4];
    for (int i = 0; i < 4; ++i) b[i] = static_cast<unsigned char>(x >> (8 * i));
    bytes(b, 4);
  }
};

void hex_line(std::FILE* f, const char* key, const std::vector<double>& v) {
  std::fprintf(f, "%s", key);
  for (double x : v) std::fprintf(f, " %016llx", static_cast<unsigned long long>(bits(x)));
  std::fprintf(f, "\n");
}

void record_case(std::FILE* f, long id, const char* what, const Input& in) {
  std::fprintf(f, "case %ld %s\n", id, what);
  hex_line(f, "points", in.points);
  hex_line(f, "normals", in.normals_or_k);
  std::fprintf(f, "args %016llx %016llx %d %016llx\n", static_cast<unsigned long long>(bits(in.q)),
               static_cast<unsigned long long>(bits(in.theta)), in.dim,
               static_cast<unsigned long long>(bits(in.eps)));
  const Flat c = cpp_complex(in.points, in.q, in.theta, in.normals_or_k, in.dim, in.eps);
  if (!c.error.empty()) {
    std::fprintf(f, "complex error %s\n", c.error.c_str());
  } else {
    Fnv h;
    h.bytes(c.dims.data(), c.dims.size());
    for (std::uint64_t b : c.values) h.u64(b);
    for (std::uint32_t o : c.offsets) h.u32(o);
    for (std::int32_t v : c.vertices) h.u32(static_cast<std::uint32_t>(v));
    std::fprintf(f, "complex ok %zu %016llx\n", c.values.size(), static_cast<unsigned long long>(h.h));
  }
  const Geo g = cpp_geometry(in.points, in.q, in.theta, in.normals_or_k);
  if (!g.error.empty()) {
    std::fprintf(f, "geometry error %s\n", g.error.c_str());
  } else {
    Fnv h;
    for (std::uint64_t b : g.values) h.u64(b);
    std::fprintf(f, "geometry ok %zu %016llx\n", g.values.size(), static_cast<unsigned long long>(h.h));
  }
  std::fprintf(f, "end\n");
}

/// Engine refusals and edge cases the TypeScript checks keep from the
/// module: odd and short coordinate arrays, non-finite coordinates, normals
/// of the wrong length, k of 1, 2.5, NaN and 1e10, out-of-range q and theta,
/// negative caps, a cutoff of 0 or NaN.
std::vector<std::pair<const char*, Input>> hand_cases() {
  const double inf = std::numeric_limits<double>::infinity(), nan = std::nan("");
  Input base;
  base.points = {0, 0, 1, 0, 0.5, 0.9, 1.5, 1.1, -0.4, 0.7};
  base.normals_or_k = {3};
  base.q = 0.3;
  base.theta = kPi / 3;
  base.dim = 2;
  base.eps = inf;
  std::vector<std::pair<const char*, Input>> out;
  auto with = [&](const char* name, auto edit) {
    Input in = base;
    edit(in);
    out.push_back({name, in});
  };
  with("base", [](Input&) {});
  with("odd_length", [](Input& in) { in.points.pop_back(); });
  with("one_point", [](Input& in) { in.points.resize(2); });
  with("empty", [](Input& in) { in.points.clear(); });
  with("nan_coordinate", [&](Input& in) { in.points[3] = nan; });
  with("inf_coordinate", [&](Input& in) { in.points[0] = -inf; });
  with("normals_length_2", [](Input& in) { in.normals_or_k = {1, 0}; });
  with("normals_length_short", [](Input& in) { in.normals_or_k = {1, 0, 0, 1, 1, 0, 0, 1}; });
  with("normals_length_long", [](Input& in) { in.normals_or_k.assign(12, 1.0); });
  with("normals_empty", [](Input& in) { in.normals_or_k.clear(); });
  with("k_1", [](Input& in) { in.normals_or_k = {1}; });
  with("k_2_5", [](Input& in) { in.normals_or_k = {2.5}; });
  with("k_nan", [&](Input& in) { in.normals_or_k = {nan}; });
  with("k_inf", [&](Input& in) { in.normals_or_k = {inf}; });
  with("k_1e10", [](Input& in) { in.normals_or_k = {1e10}; });
  with("k_2147483647", [](Input& in) { in.normals_or_k = {2147483647.0}; });
  with("normal_zero", [](Input& in) { in.normals_or_k = {0, 0, 1, 0, 0, 1, 1, 0, 0, 1}; });
  with("normal_short", [](Input& in) { in.normals_or_k = {0.5, 0, 1, 0, 0, 1, 1, 0, 0, 1}; });
  with("normal_long", [](Input& in) { in.normals_or_k = {2, 0, 1, 0, 0, 1, 1, 0, 0, 1}; });
  with("normal_nan", [&](Input& in) { in.normals_or_k = {nan, 0, 1, 0, 0, 1, 1, 0, 0, 1}; });
  with("q_negative", [](Input& in) { in.q = -0.1; });
  with("q_above_1", [](Input& in) { in.q = 1.5; });
  with("q_nan", [&](Input& in) { in.q = nan; });
  with("theta_zero", [](Input& in) { in.theta = 0; });
  with("theta_above", [](Input& in) { in.theta = 2; });
  with("theta_nan", [&](Input& in) { in.theta = nan; });
  with("dim_negative", [](Input& in) { in.dim = -1; });
  with("dim_0_bad_q", [](Input& in) { in.dim = 0; in.q = 2; });
  with("eps_zero", [](Input& in) { in.eps = 0; });
  with("eps_negative", [](Input& in) { in.eps = -1; });
  with("eps_nan", [&](Input& in) { in.eps = nan; });
  with("bad_q_and_zero_normal", [](Input& in) { in.q = 2; in.normals_or_k = {0, 0, 1, 0, 0, 1, 1, 0, 0, 1}; });
  return out;
}

int record_mode(long cases, std::uint64_t seed, const char* path) {
  std::FILE* f = std::fopen(path, "w");
  if (!f) return 2;
  std::fprintf(f, "tda-wasm wing differential, format 1\n");
  long id = 0;
  for (auto& [name, in] : hand_cases()) record_case(f, id++, name, in);
  std::mt19937_64 rng(seed);
  for (long c = 0; c < cases; ++c) {
    Input in = make_input(rng);
    if (in.eps_at_birth) {
      const OldOut all = buildWingOld(in.points, in.q, in.theta, in.normals_or_k, std::max(in.dim, 1),
                                      std::numeric_limits<double>::infinity());
      if (all.error.empty() && !all.w.empty()) in.eps = all.w[static_cast<std::size_t>(rng() % all.w.size())];
    }
    record_case(f, id++, kCategories[in.category], in);
  }
  std::fclose(f);
  std::printf("recorded %ld cases (%zu by hand, %ld from seed %llu) to %s\n", id, hand_cases().size(), cases,
              static_cast<unsigned long long>(seed), path);
  return 0;
}

// ---- timing ------------------------------------------------------------------

double now_ms() {
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

int time_mode(int rounds) {
  struct Case {
    const char* name;
    int n;
    bool estimated;
    double q;
    int dim;
    double eps;
  };
  const double inf = std::numeric_limits<double>::infinity();
  const Case cases[] = {
      {"est_k6_q0.3_n200_d2_eps0.3", 200, true, 0.3, 2, 0.3}, {"sup_q0.3_n200_d2_eps0.3", 200, false, 0.3, 2, 0.3},
      {"sup_q0_n500_d1", 500, false, 0.0, 1, inf},           {"est_k6_q0.3_n500_d1", 500, true, 0.3, 1, inf},
      {"sup_q0.5_n1000_d1", 1000, false, 0.5, 1, inf},       {"est_k6_q0.5_n1000_d1_eps0.2", 1000, true, 0.5, 1, 0.2},
  };
  for (const auto& k : cases) {
    // A noisy closed curve (two lobes), unit scale, with radial normals.
    std::mt19937_64 rng(1234 + k.n);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    std::vector<double> p, nrm;
    for (int i = 0; i < k.n; ++i) {
      const double a = 2 * kPi * i / k.n;
      const double r = 1 + 0.3 * tda_probe_libm_cos(2 * a) + 0.01 * u(rng);
      const double x = r * tda_probe_libm_cos(a), y = r * tda_probe_libm_sin(a);
      p.push_back(x);
      p.push_back(y);
      const double l = std::sqrt(x * x + y * y);
      nrm.push_back(x / l);
      nrm.push_back(y / l);
    }
    const std::vector<double> nk = k.estimated ? std::vector<double>{6.0} : nrm;
    const double theta = kPi / 3;
    const Flat a = cpp_complex(p, k.q, theta, nk, k.dim, k.eps);
    const Flat b = rust_complex(p, k.q, theta, nk, k.dim, k.eps);
    const bool same = a == b && cpp_geometry(p, k.q, theta, nk) == rust_geometry(p, k.q, theta, nk);
    std::vector<double> ct, rt;
    for (int r = 0; r < rounds; ++r) {
      for (int side = 0; side < 2; ++side) {
        const bool is_rust = ((r + side) % 2) == 1;
        const double t0 = now_ms();
        const Flat f = is_rust ? rust_complex(p, k.q, theta, nk, k.dim, k.eps)
                               : cpp_complex(p, k.q, theta, nk, k.dim, k.eps);
        (is_rust ? rt : ct).push_back(now_ms() - t0);
        if (f.values.size() != a.values.size()) std::abort();
      }
    }
    auto med = [](std::vector<double> v) {
      std::sort(v.begin(), v.end());
      return v[v.size() / 2];
    };
    std::printf("%-30s simplices %8zu identical %s | C++ %9.3f ms, Rust %9.3f ms, Rust/C++ %.3f\n", k.name,
                a.values.size(), same ? "yes" : "NO", med(ct), med(rt), med(rt) / med(ct));
  }
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "check";
  if (mode == "check") {
    return check(argc > 2 ? std::atol(argv[2]) : 100000, argc > 3 ? std::strtoull(argv[3], nullptr, 10) : 1);
  }
  if (mode == "time") return time_mode(argc > 2 ? std::atoi(argv[2]) : 11);
  if (mode == "record" && argc > 4) {
    return record_mode(std::atol(argv[2]), std::strtoull(argv[3], nullptr, 10), argv[4]);
  }
  std::fprintf(stderr,
               "usage: differential check [cases] [seed] | differential time [rounds] | "
               "differential record <cases> <seed> <file>\n");
  return 2;
}
