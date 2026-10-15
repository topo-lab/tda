// Native differential and timing harness for the Rust ellipsoids and
// Rips-type ellipsoid complex (rust/tda-core/src/ellipsoid, through the C
// ABI of rust/tda-core-c/src/ellipsoid.rs, linked as a static library)
// against the C++ they replaced (test/native/ellipsoid_complex.hpp, until
// 2026-10-15 src/geom/, and the
// glue's makeEllipsoidOptions, copied below), in one process on the same
// inputs.
//
//   benchmarks/rust_ellipsoid/run.sh [cases] [pairs] [rounds]
//   build/differential check [clouds] [pairs]   # agreement (100000 each)
//   build/differential time [rounds]            # alternating-round timings
//   build/differential record <per> <file>      # the committed engine fixture
//
// The C++ header's std::hypot is redirected to the Rust probe of the `libm`
// crate's hypot (musl's, which the Emscripten module links), so both sides
// run the module's arithmetic; with Apple's hypot the 2D fits would differ
// in the last bits in about 3% of values (research report 03).
//
// Compared: (1) pairs: two ellipsoids from random centres, frames and
// semi-axis profiles, every field of finalize_ellipsoid (shape, inverse,
// Cholesky factor) and of ellipsoid_pair_birth (radius, both bounds, mu,
// iterations, converged), or the same refusal; (2) clouds: the fitted
// ellipsoids (centre, frame, semi-axes) and the Rips-type complex (the old
// path: the C++ edges handed to the core's flag builder, as
// buildEllipsoidRips did) in its documented order, or the same refusal kind
// and message. "Identical" means every double as a bit pattern.
#include <cmath>

extern "C" double tda_probe_libm_hypot(double x, double y);
#ifndef TDADIFF_PLATFORM_HYPOT  // -DTDADIFF_PLATFORM_HYPOT: the harness's sensitivity check
namespace std {
inline double tdadiff_hypot(double x, double y) { return tda_probe_libm_hypot(x, y); }
}  // namespace std
#define hypot tdadiff_hypot
#endif
#include "../../test/native/ellipsoid_complex.hpp"
#undef hypot

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <random>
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
TdaComplexResult tda_ellipsoid_rips_complex(const double* points, std::size_t len, std::int32_t dimension,
                                            std::int32_t neighborhood_size, double axes_ratio,
                                            std::int32_t max_simplex_dim, double max_filtration);
TdaResult tda_ellipsoid_geometry(const double* points, std::size_t len, std::int32_t dimension,
                                 std::int32_t neighborhood_size, double axes_ratio);
std::uint32_t tda_probe_ellipsoid_pair(std::uint32_t dim, const double* ca, const double* fa, const double* la,
                                       const double* cb, const double* fb, const double* lb, double tolerance,
                                       std::int32_t max_iterations, double* out);
TdaComplexResult tda_complex_flag_edges(std::uint32_t n, const std::uint32_t* u, const std::uint32_t* v,
                                        const double* w, std::size_t m, std::uint32_t max_dim);
TdaResult tda_complex_prepare(TdaComplex* complex, std::uint32_t vertices, std::uint32_t facets);
TdaComplexView tda_complex_view(const TdaComplex* complex);
void tda_complex_free(TdaComplex* complex);
void tda_result_free(TdaResult* result);
void tda_error_free(char* error, std::size_t error_len);
}

namespace {

// ---- the old glue (src/persistent_cohomology.cpp at 24595652), verbatim ------

tdageom::EllipsoidOptions makeEllipsoidOptions(const std::vector<double>& points, int dimension,
                                               int neighborhood_size, double axes_ratio, double max_filtration) {
  if (dimension != 2 && dimension != 3) {
    throw std::invalid_argument("Ellipsoid complex supports dimension 2 and 3 only, got " +
                                std::to_string(dimension));
  }
  if (points.size() % static_cast<std::size_t>(dimension) != 0) {
    throw std::invalid_argument("Points length must be multiple of dimension, got " +
                                std::to_string(points.size()) + " points with dimension " +
                                std::to_string(dimension));
  }
  const std::size_t num_points = points.size() / static_cast<std::size_t>(dimension);
  if (num_points < 2) {
    throw std::invalid_argument("Need at least 2 points for the ellipsoid complex, got " +
                                std::to_string(num_points));
  }
  if (neighborhood_size < 2) {
    throw std::invalid_argument("neighborhood_size must be at least 2, got " + std::to_string(neighborhood_size));
  }
  tdageom::EllipsoidOptions options;
  options.neighborhood_size = neighborhood_size;
  if (axes_ratio > 0.0) {
    options.axes_mode = tdageom::EllipsoidAxesMode::FixedRatio;
    options.axes_ratio = axes_ratio;
  } else {
    options.axes_mode = tdageom::EllipsoidAxesMode::PcaSingularValues;
  }
  if (max_filtration > 0.0) options.max_filtration = max_filtration;
  return options;
}

struct Input {
  std::vector<double> points;
  int dim = 2;
  int k = 5;
  double ratio = 2.0;
  int max_dim = 2;
  double cutoff = 0.0;
};

struct Out {
  int kind = 0;  // 0 ok, 1 invalid_argument, 2 length_error, 3 runtime_error
  std::string error;
  std::vector<double> geometry;
  std::vector<std::uint8_t> dims;
  std::vector<double> values;
  std::vector<std::uint32_t> offsets;
  std::vector<std::int32_t> vertices;
};

void readComplex(TdaComplex* c, Out& out) {
  TdaResult p = tda_complex_prepare(c, 1, 0);
  tda_result_free(&p);
  const TdaComplexView v = tda_complex_view(c);
  out.dims.assign(v.dims, v.dims + v.len);
  out.values.assign(v.values, v.values + v.len);
  out.offsets.assign(v.offsets, v.offsets + v.len + 1);
  out.vertices.assign(v.vertices, v.vertices + v.offsets[v.len]);
}

template <class F>
void guarded(Out& out, F&& f) {
  try {
    f();
  } catch (const std::invalid_argument& e) {
    out = Out{};
    out.kind = 1;
    out.error = e.what();
  } catch (const std::length_error& e) {
    out = Out{};
    out.kind = 2;
    out.error = e.what();
  } catch (const std::runtime_error& e) {
    out = Out{};
    out.kind = 3;
    out.error = e.what();
  }
}

Out geometryCpp(const Input& in) {
  Out out;
  guarded(out, [&] {
    const auto options = makeEllipsoidOptions(in.points, in.dim, in.k, in.ratio, 0.0);
    for (const auto& fit : tdageom::fit_ellipsoids(in.points, in.dim, options)) {
      out.geometry.insert(out.geometry.end(), fit.center.begin(), fit.center.end());
      out.geometry.insert(out.geometry.end(), fit.frame.begin(), fit.frame.end());
      out.geometry.insert(out.geometry.end(), fit.semi_axes.begin(), fit.semi_axes.end());
    }
  });
  return out;
}

Out geometryRust(const Input& in) {
  Out out;
  TdaResult r = tda_ellipsoid_geometry(in.points.data(), in.points.size(), in.dim, in.k, in.ratio);
  if (r.status != 0) {
    out.kind = static_cast<int>(r.status);
    out.error.assign(r.error, r.error_len);
  } else {
    out.geometry.assign(r.data, r.data + r.len);
  }
  tda_result_free(&r);
  return out;
}

Out ripsCpp(const Input& in) {
  Out out;
  guarded(out, [&] {
    const auto options = makeEllipsoidOptions(in.points, in.dim, in.k, in.ratio, in.cutoff);
    const auto n = static_cast<std::uint32_t>(in.points.size() / static_cast<std::size_t>(in.dim));
    std::vector<std::uint32_t> u, v;
    std::vector<double> w;
    if (in.max_dim >= 1) {
      const auto stream = tdageom::ellipsoid_rips_edges(in.points, in.dim, options);
      for (const auto& e : stream.edges) {
        u.push_back(static_cast<std::uint32_t>(e.u));
        v.push_back(static_cast<std::uint32_t>(e.v));
        w.push_back(e.filtration);
      }
    }
    TdaComplexResult r =
        tda_complex_flag_edges(n, u.data(), v.data(), w.data(), w.size(), static_cast<std::uint32_t>(std::max(in.max_dim, 0)));
    if (r.status != 0) {
      out.kind = static_cast<int>(r.status);
      out.error.assign(r.error, r.error_len);
      tda_error_free(r.error, r.error_len);
      return;
    }
    readComplex(r.complex, out);
    tda_complex_free(r.complex);
  });
  return out;
}

Out ripsRust(const Input& in) {
  Out out;
  TdaComplexResult r =
      tda_ellipsoid_rips_complex(in.points.data(), in.points.size(), in.dim, in.k, in.ratio, in.max_dim, in.cutoff);
  if (r.status != 0) {
    out.kind = static_cast<int>(r.status);
    out.error.assign(r.error, r.error_len);
    tda_error_free(r.error, r.error_len);
    return out;
  }
  readComplex(r.complex, out);
  tda_complex_free(r.complex);
  return out;
}

bool sameBits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

std::string compare(const Out& a, const Out& b) {
  if (a.kind != b.kind || a.error != b.error) {
    return "refusal: C++ " + std::to_string(a.kind) + " '" + a.error + "', Rust " + std::to_string(b.kind) + " '" +
           b.error + "'";
  }
  if (!sameBits(a.geometry, b.geometry)) return "geometry";
  if (a.dims != b.dims) return "dimensions";
  if (!sameBits(a.values, b.values)) return "values";
  if (a.offsets != b.offsets) return "offsets";
  if (a.vertices != b.vertices) return "vertices";
  return "";
}

// ---- inputs ------------------------------------------------------------------

struct Gen {
  std::mt19937_64 rng;
  explicit Gen(std::uint64_t seed) : rng(seed) {}
  double unit() { return std::uniform_real_distribution<double>(0.0, 1.0)(rng); }
  double range(double lo, double hi) { return lo + (hi - lo) * unit(); }
  int below(int n) { return static_cast<int>(rng() % static_cast<std::uint64_t>(n)); }
};

constexpr double kRatios[] = {1.0, 1.0, 1.5, 2.0, 3.5, 10.0, 100.0, 1e3, 1e4, 1e6, 1e7, 0.0, 0.0, 0.0};

Input randomCloud(std::uint64_t c, int* category) {
  Gen g(0x2545f4914f6cdd1dull ^ (c * 0x9e3779b97f4a7c15ull));
  Input in;
  const int cat = static_cast<int>(c % 10);
  *category = cat;
  in.dim = 2 + g.below(2);
  int n = 2 + g.below(38);
  auto& p = in.points;
  auto push_row = [&](double x, double y, double z) {
    p.push_back(x);
    p.push_back(y);
    if (in.dim == 3) p.push_back(z);
  };
  switch (cat) {
    case 0: {  // uniform at a random scale
      const double s = std::pow(10.0, g.range(-3.0, 3.0));
      for (int i = 0; i < n; ++i) push_row(s * g.range(-1, 1), s * g.range(-1, 1), s * g.range(-1, 1));
      break;
    }
    case 1: {  // noisy circle or sphere-like shell (inputs made here, the same for both sides)
      const double noise = std::pow(10.0, g.range(-6.0, -1.0));
      for (int i = 0; i < n; ++i) {
        const double t = 6.283185307179586 * g.unit(), z = g.range(-1, 1), r = std::sqrt(1 - z * z);
        if (in.dim == 2) push_row(std::cos(t) + noise * g.range(-1, 1), std::sin(t) + noise * g.range(-1, 1), 0);
        else push_row(r * std::cos(t) + noise * g.range(-1, 1), r * std::sin(t) + noise * g.range(-1, 1), z);
      }
      break;
    }
    case 2: {  // integer grids: ties in the neighbour order
      const int side = in.dim == 2 ? 2 + g.below(6) : 2 + g.below(3);
      for (int i = 0; i < side; ++i)
        for (int j = 0; j < side; ++j)
          if (in.dim == 2) push_row(i, j, 0);
          else
            for (int k = 0; k < side; ++k) push_row(i, j, k);
      break;
    }
    case 3: {  // collinear
      const double a = g.range(-1, 1), b = g.below(2) ? 0.0 : g.range(-1, 1), cc = g.range(-1, 1);
      for (int i = 0; i < n; ++i) {
        const double t = g.below(2) ? double(i) : g.range(-2, 2);
        push_row(a * t, b * t, cc * t);
      }
      break;
    }
    case 4: {  // coplanar (3D) or near-collinear (2D)
      for (int i = 0; i < n; ++i) push_row(g.range(-1, 1), in.dim == 2 ? 1e-9 * g.range(-1, 1) : g.range(-1, 1), 0.25);
      break;
    }
    case 5: {  // duplicates
      for (int i = 0; i < n; ++i) {
        const double x = g.range(-1, 1), y = g.range(-1, 1), z = g.range(-1, 1);
        const int copies = 1 + g.below(3);
        for (int k = 0; k < copies; ++k) push_row(x, y, z);
      }
      break;
    }
    case 6: {  // far from the origin
      const double off = std::pow(10.0, g.range(4.0, 9.0)), s = std::pow(10.0, g.range(-3.0, 0.0));
      for (int i = 0; i < n; ++i) push_row(off + s * g.range(-1, 1), off + s * g.range(-1, 1), off + s * g.range(-1, 1));
      break;
    }
    case 7: {  // extreme scales
      const double s = g.below(2) ? 1e-150 : 1e150;
      for (int i = 0; i < n; ++i) push_row(s * g.range(-1, 1), s * g.range(-1, 1), s * g.range(-1, 1));
      break;
    }
    case 8: {  // clusters
      const int k = 1 + g.below(4);
      std::vector<double> centres;
      for (int i = 0; i < 3 * k; ++i) centres.push_back(g.range(-5, 5));
      for (int i = 0; i < n; ++i) {
        const int c0 = g.below(k);
        const double s = g.below(5) == 0 ? 2.0 : 0.1;
        push_row(centres[3 * c0] + s * g.range(-1, 1), centres[3 * c0 + 1] + s * g.range(-1, 1),
                 centres[3 * c0 + 2] + s * g.range(-1, 1));
      }
      break;
    }
    default: {  // 2 to 4 points, coincident or not
      n = 2 + g.below(3);
      const bool same = g.below(2);
      const double x = g.range(-1, 1), y = g.range(-1, 1), z = g.range(-1, 1);
      for (int i = 0; i < n; ++i)
        if (same) push_row(x, y, z);
        else push_row(g.range(-1, 1), g.range(-1, 1), g.range(-1, 1));
      break;
    }
  }
  const int count = static_cast<int>(p.size()) / in.dim;
  in.k = 2 + g.below(std::max(count, 2) + 2);
  in.ratio = g.below(4) == 0 ? g.range(1.0, 20.0) : kRatios[g.below(14)];
  in.max_dim = g.below(4);
  if (g.below(2)) {
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (double x : p) {
      lo = std::min(lo, x);
      hi = std::max(hi, x);
    }
    in.cutoff = (hi - lo) * g.range(0.05, 1.5);
    if (!(in.cutoff > 0.0)) in.cutoff = 0.0;
  }
  return in;
}

std::vector<Input> edgeCases() {
  std::vector<Input> out;
  const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
  auto add = [&](std::vector<double> p, int dim, int k, double ratio, int max_dim, double cutoff) {
    Input in;
    in.points = std::move(p);
    in.dim = dim;
    in.k = k;
    in.ratio = ratio;
    in.max_dim = max_dim;
    in.cutoff = cutoff;
    out.push_back(in);
  };
  const std::vector<double> sq{0, 0, 1, 0, 0, 1, 1, 1};
  for (int dim : {0, 1, 4, -3}) add(sq, dim, 3, 2.0, 2, 0.0);
  add({0, 0, 1}, 2, 3, 2.0, 2, 0.0);
  add({0, 0}, 2, 3, 2.0, 2, 0.0);
  add({}, 3, 3, 2.0, 2, 0.0);
  for (int k : {1, 0, -5}) add(sq, 2, k, 2.0, 2, 0.0);
  add({0, 0, nan, 1}, 2, 2, 2.0, 2, 0.0);
  add({0, 0, inf, 1}, 2, 2, 2.0, 2, 0.0);
  for (double r : {0.5, nan, inf, -1.0, 1e300}) add(sq, 2, 3, r, 2, 0.0);
  for (double cut : {-1.0, nan, inf, 1e-300}) add(sq, 2, 3, 2.0, 2, cut);
  add(sq, 2, 3, 2.0, -1, 0.0);
  add(sq, 2, 3, 2.0, 0, 0.0);
  add(sq, 2, 3, 2.0, 9, 0.0);
  add(sq, 2, 1000, 1e8, 2, 0.0);
  return out;
}

/// A random rotation (dim 2: an angle; dim 3: Euler angles), rows orthonormal.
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

/// Pairs: the spike's six categories (report 03, Spike 2).
int checkPairs(std::uint64_t pairs) {
  std::uint64_t same = 0, refused = 0, failures = 0, unconverged = 0;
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
    // C++
    std::vector<double> want;
    int want_status = 0;
    try {
      auto make = [&](const double* c0, const double* f, const double* l) {
        tdageom::Ellipsoid e;
        e.dim = dim;
        e.center.assign(c0, c0 + dim);
        e.frame.assign(f, f + dim * dim);
        e.semi_axes.assign(l, l + dim);
        tdageom::finalize_ellipsoid(e);
        return e;
      };
      const auto ea = make(ca, fa, la), eb = make(cb, fb, lb);
      const auto p = tdageom::ellipsoid_pair_birth(ea, eb, tol, iters);
      for (const auto* e : {&ea, &eb})
        for (const auto* m : {&e->shape, &e->inverse_shape, &e->shape_cholesky}) want.insert(want.end(), m->begin(), m->end());
      want.insert(want.end(), {p.radius, p.radius_lower, p.radius_upper, p.mu, double(p.iterations), p.converged ? 1.0 : 0.0});
      if (!p.converged) ++unconverged;
    } catch (const std::runtime_error&) {
      want_status = 3;
    }
    std::vector<double> got(static_cast<std::size_t>(6 * dim * dim + 6));
    const int got_status = static_cast<int>(tda_probe_ellipsoid_pair(dim, ca, fa, la, cb, fb, lb, tol, iters, got.data()));
    if (got_status != want_status || (want_status == 0 && !sameBits(got, want))) {
      if (++failures <= 10) std::printf("pair %llu (dim %d, category %d) differs\n", (unsigned long long)c, dim, cat);
      continue;
    }
    ++same;
    if (want_status != 0) ++refused;
  }
  std::printf("pairs: %llu/%llu identical (%llu refused by both: shape not positive definite; %llu unconverged in "
              "both)\n",
              (unsigned long long)same, (unsigned long long)pairs, (unsigned long long)refused,
              (unsigned long long)unconverged);
  return failures == 0 ? 0 : 1;
}

int checkClouds(std::uint64_t clouds) {
  std::uint64_t same = 0, refused = 0, simplices = 0, failures = 0, per_cat[10] = {}, fits = 0;
  for (std::uint64_t c = 0; c < clouds; ++c) {
    int cat = 0;
    const Input in = randomCloud(c, &cat);
    const Out ga = geometryCpp(in), gb = geometryRust(in);
    const Out ra = ripsCpp(in), rb = ripsRust(in);
    std::string diff = compare(ga, gb);
    if (diff.empty()) diff = compare(ra, rb);
    if (!diff.empty()) {
      if (++failures <= 10) std::printf("cloud %llu (category %d): %s\n", (unsigned long long)c, cat, diff.c_str());
      continue;
    }
    ++same;
    ++per_cat[cat];
    if (ra.kind != 0) ++refused;
    simplices += ra.values.size();
    fits += ga.geometry.size() / static_cast<std::size_t>(2 * in.dim + in.dim * in.dim);
  }
  std::printf("clouds: %llu/%llu identical (%llu refusals), %llu ellipsoids fitted, %llu simplices\n",
              (unsigned long long)same, (unsigned long long)clouds, (unsigned long long)refused,
              (unsigned long long)fits, (unsigned long long)simplices);
  std::printf("by category:");
  for (int i = 0; i < 10; ++i) std::printf(" %d:%llu", i, (unsigned long long)per_cat[i]);
  std::printf("\n");
  std::uint64_t edge_same = 0, edge_refused = 0;
  const auto edges = edgeCases();
  for (std::size_t i = 0; i < edges.size(); ++i) {
    std::string diff = compare(geometryCpp(edges[i]), geometryRust(edges[i]));
    const Out ra = ripsCpp(edges[i]);
    if (diff.empty()) diff = compare(ra, ripsRust(edges[i]));
    if (!diff.empty()) {
      ++failures;
      std::printf("edge case %zu: %s\n", i, diff.c_str());
    } else {
      ++edge_same;
      if (ra.kind != 0) ++edge_refused;
    }
  }
  std::printf("edge cases: %llu/%zu identical (%llu refusals)\n", (unsigned long long)edge_same, edges.size(),
              (unsigned long long)edge_refused);
  return failures == 0 ? 0 : 1;
}

double seconds(const std::chrono::steady_clock::time_point& t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

int timeMode(int rounds) {
  struct Bench {
    const char* name;
    Input in;
    bool fit_only = false;
  };
  std::vector<Bench> benches;
  Gen g(11);
  Input f2;
  f2.dim = 2;
  for (int i = 0; i < 2 * 3000; ++i) f2.points.push_back(g.range(-1, 1));
  f2.k = 10;
  f2.ratio = 3.0;
  benches.push_back({"fit only, 2D, 3000 points, k 10, ratio 3", f2, true});
  Input f3;
  f3.dim = 3;
  for (int i = 0; i < 3 * 3000; ++i) f3.points.push_back(g.range(-1, 1));
  f3.k = 12;
  f3.ratio = 0.0;
  benches.push_back({"fit only, 3D, 3000 points, k 12, 'pca'", f3, true});
  Input a;
  a.dim = 2;
  for (int i = 0; i < 2 * 600; ++i) a.points.push_back(g.range(-1, 1));
  a.k = 10;
  a.ratio = 3.0;
  a.max_dim = 1;
  benches.push_back({"2D, 600 points, k 10, ratio 3, edges only", a, false});
  Input b;
  b.dim = 3;
  for (int i = 0; i < 3 * 400; ++i) b.points.push_back(g.range(-1, 1));
  b.k = 12;
  b.ratio = 0.0;
  b.max_dim = 2;
  b.cutoff = 0.3;
  benches.push_back({"3D, 400 points, k 12, 'pca', cutoff 0.3, triangles", b, false});
  std::printf("| input | C++ median (s) | Rust median (s) | Rust / C++ |\n|---|---:|---:|---:|\n");
  for (const auto& bench : benches) {
    const auto cpp = bench.fit_only ? geometryCpp : ripsCpp;
    const auto rust = bench.fit_only ? geometryRust : ripsRust;
    const std::string diff = compare(cpp(bench.in), rust(bench.in));
    if (!diff.empty()) {
      std::printf("%s: outputs differ (%s); not timed\n", bench.name, diff.c_str());
      return 1;
    }
    std::vector<double> tc, tr;
    for (int r = 0; r < rounds; ++r) {
      auto t0 = std::chrono::steady_clock::now();
      const Out x = cpp(bench.in);
      tc.push_back(seconds(t0));
      t0 = std::chrono::steady_clock::now();
      const Out y = rust(bench.in);
      tr.push_back(seconds(t0));
      if (x.values.size() != y.values.size() || x.geometry.size() != y.geometry.size()) return 1;
    }
    std::sort(tc.begin(), tc.end());
    std::sort(tr.begin(), tr.end());
    const double mc = tc[tc.size() / 2], mr = tr[tr.size() / 2];
    std::printf("| %s | %.4f | %.4f | %.2f |\n", bench.name, mc, mr, mr / mc);
  }
  return 0;
}


// ---- record: committed engine fixtures -----------------------------------------

/// FNV-1a (64-bit) over the outputs' bytes, in the order the Rust test
/// (rust/tda-core/tests/ellipsoid_engine_fixtures.rs) hashes them: the
/// geometry, then the complex's values (doubles as their little-endian IEEE
/// bits), offsets (u32) and vertices (i32).
std::uint64_t fnv(const Out& o) {
  std::uint64_t h = 0xcbf29ce484222325ull;
  auto bytes = [&](const void* p, std::size_t n) {
    const auto* b = static_cast<const unsigned char*>(p);
    for (std::size_t i = 0; i < n; ++i) {
      h ^= b[i];
      h *= 0x100000001b3ull;
    }
  };
  bytes(o.geometry.data(), o.geometry.size() * sizeof(double));
  bytes(o.values.data(), o.values.size() * sizeof(double));
  bytes(o.offsets.data(), o.offsets.size() * sizeof(std::uint32_t));
  bytes(o.vertices.data(), o.vertices.size() * sizeof(std::int32_t));
  return h;
}

std::string num(double x) {
  if (x == std::numeric_limits<double>::infinity()) return "inf";
  if (x == -std::numeric_limits<double>::infinity()) return "-inf";
  if (std::isnan(x)) return "nan";
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.17g", x);
  return buf;
}

const char* kindName(int kind) { return kind == 1 ? "invalid" : kind == 2 ? "toolarge" : "failed"; }

/// Writes `out`: the first `per` random clouds of each category (simplex cap
/// at most 2), clouds whose cutoff equals one of their edge values (balls on
/// an integer grid, where the pruning bound equals the birth, and seeded
/// clouds at a recorded edge value), and every edge case; for each, the
/// C++'s fitted ellipsoids and Rips-type complex: a hash of every output
/// and counts, or the refusal's kind and text. For the Rust replay without
/// the C++ (review 17, E1 and E2).
int record(std::uint64_t per, const char* path) {
  std::FILE* f = std::fopen(path, "w");
  if (!f) return 2;
  std::fprintf(f, "tda-wasm ellipsoid engine cases, format 1\n");
  std::fprintf(f, "# Recorded by benchmarks/rust_ellipsoid/differential.cpp (record %llu) from the C++ header\n",
               (unsigned long long)per);
  std::fprintf(f, "# test/native/ellipsoid_complex.hpp with musl's hypot (the libm crate's) and the old glue\n");
  std::fprintf(f, "# (makeEllipsoidOptions, the core's flag builder). Per case: d, args (k, ratio, maxSimplexDim,\n");
  std::fprintf(f, "# cutoff), points, then for the fit and for the complex either `<what> ok <fnv-1a 64> <count>`\n");
  std::fprintf(f, "# (ellipsoids fitted, simplices) or `<what> error <invalid|failed|toolarge> <message>`.\n");
  std::fprintf(f, "# Never edit; append cases with a new tag.\n");
  std::uint64_t written = 0;
  auto write = [&](const std::string& name, const Input& in) {
    std::fprintf(f, "case %s\nd %d\nargs %d %s %d %s\npoints", name.c_str(), in.dim, in.k, num(in.ratio).c_str(),
                 in.max_dim, num(in.cutoff).c_str());
    for (double x : in.points) std::fprintf(f, " %s", num(x).c_str());
    std::fprintf(f, "\n");
    const Out g = geometryCpp(in), r = ripsCpp(in);
    const int stride = 2 * std::max(in.dim, 1) + in.dim * in.dim;
    if (g.kind) std::fprintf(f, "geometry error %s %s\n", kindName(g.kind), g.error.c_str());
    else std::fprintf(f, "geometry ok %016llx %zu\n", (unsigned long long)fnv(g), g.geometry.size() / std::size_t(stride));
    if (r.kind) std::fprintf(f, "rips error %s %s\n", kindName(r.kind), r.error.c_str());
    else std::fprintf(f, "rips ok %016llx %zu\n", (unsigned long long)fnv(r), r.values.size());
    ++written;
  };
  std::uint64_t taken[10] = {};
  for (std::uint64_t c = 0;; ++c) {
    std::uint64_t total = 0;
    for (auto t : taken) total += t;
    if (total >= 10 * per) break;
    int cat = 0;
    Input in = randomCloud(c, &cat);
    if (taken[cat] >= per) continue;
    ++taken[cat];
    in.max_dim = std::min(in.max_dim, 2);
    write("random_" + std::to_string(c), in);
  }
  // The cutoff on an edge value: balls (ratio 1) on a grid, where the pruning
  // bound 2|v| / (sa + sb) equals the birth, at the grid's distances; and
  // seeded clouds at a value the uncut complex has.
  for (int side : {3, 4}) {
    for (double cut : {1.0, std::sqrt(2.0), 2.0}) {
      Input in;
      in.dim = 2;
      for (int i = 0; i < side; ++i)
        for (int j = 0; j < side; ++j) {
          in.points.push_back(i);
          in.points.push_back(j);
        }
      in.k = 4;
      in.ratio = 1.0;
      in.max_dim = 2;
      in.cutoff = cut;
      write("grid_balls_" + std::to_string(side) + "_cut_" + num(cut), in);
    }
  }
  for (std::uint64_t c = 0, made = 0; made < 40; ++c) {
    int cat = 0;
    Input in = randomCloud(c * 7 + 3, &cat);
    in.cutoff = 0.0;
    in.max_dim = 1;
    const Out full = ripsCpp(in);
    if (full.kind || full.values.size() <= in.points.size() / std::size_t(in.dim)) continue;
    const std::size_t vertices = in.points.size() / std::size_t(in.dim);
    const std::size_t edges = full.values.size() - vertices;
    in.cutoff = full.values[vertices + (c % edges)];
    if (!(in.cutoff > 0.0)) continue;
    write("cut_at_edge_" + std::to_string(c * 7 + 3), in);
    ++made;
  }
  const auto edges = edgeCases();
  for (std::size_t i = 0; i < edges.size(); ++i) write("edge_" + std::to_string(i), edges[i]);
  std::fclose(f);
  std::printf("recorded %llu cases to %s\n", (unsigned long long)written, path);
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "check";
  if (mode == "check") {
    const auto clouds = argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 100000ull;
    const auto pairs = argc > 3 ? std::strtoull(argv[3], nullptr, 10) : 100000ull;
    const int a = checkPairs(pairs);
    const int b = checkClouds(clouds);
    std::printf("%s\n", a == 0 && b == 0 ? "ALL IDENTICAL" : "DIFFERENCES FOUND");
    return a | b;
  }
  if (mode == "time") return timeMode(argc > 2 ? std::atoi(argv[2]) : 11);
  if (mode == "record" && argc > 3) return record(std::strtoull(argv[2], nullptr, 10), argv[3]);
  std::fprintf(stderr, "usage: %s check [clouds] [pairs] | time [rounds] | record <per category> <file>\n", argv[0]);
  return 2;
}
