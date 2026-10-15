// Native differential and timing harness for the Rust ellipsoidal Čech
// complex (rust/tda-core/src/ellipsoid/cech.rs, through the C ABI of
// rust/tda-core-c/src/ellipsoid.rs, linked as a static library) against the
// C++ it replaced (test/native/ellipsoid_cech.hpp over ellipsoid_complex.hpp,
// until 2026-10-15 in src/geom/, and the glue's buildEllipsoidCech, copied
// below), in one process on the same inputs.
//
//   benchmarks/rust_ellipsoid_cech/run.sh [families] [clouds] [rounds]
//   build/differential check [families] [clouds]   # agreement
//   build/differential time [rounds]                # alternating-round timings
//   build/differential record <path>                # the engine oracle (see below)
//
// The C++ headers' std::hypot is redirected to the Rust probe of the `libm`
// crate's hypot (musl's, which the Emscripten module links), so both sides
// run the module's arithmetic (-DTDADIFF_PLATFORM_HYPOT keeps Apple's, the
// harness's sensitivity check).
//
// Compared, every double as a bit pattern: (1) MIR families: 1 to 8
// ellipsoids (and 17, refused) from random centres, rotations and semi-axis
// profiles (ratios up to 1e6), in eight categories (generic, near-coincident
// and coincident centres, far translations, 1e-150 and 1e150 scales, mixed
// ratios, a tight tolerance), every field of the certificate (radius, both
// bounds, witness, weights, family size, iterations, converged); (2) whole
// complexes: the clouds of benchmarks/rust_ellipsoid (ten categories:
// uniform, noisy circles and spheres, integer grids with ties, collinear,
// coplanar, duplicates, far, 1e-150 and 1e150 scales, clusters, 2 to 4
// points), maxSimplexDim 0 to 5, cutoffs on and off, the old path (the C++
// builder, halved, then the core's explicit complex, as the module did)
// against tda_ellipsoid_cech_complex in the documented order, or the same
// refusal kind and message; (3) edge cases of the arguments.
#include <cmath>

extern "C" double tda_probe_libm_hypot(double x, double y);
#ifndef TDADIFF_PLATFORM_HYPOT
namespace std {
inline double tdadiff_hypot(double x, double y) { return tda_probe_libm_hypot(x, y); }
}  // namespace std
#define hypot tdadiff_hypot
#endif
#include "../../test/native/ellipsoid_cech.hpp"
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
TdaComplexResult tda_ellipsoid_cech_complex(const double* points, std::size_t len, std::int32_t dimension,
                                            std::int32_t neighborhood_size, double axes_ratio,
                                            std::int32_t max_simplex_dim, double max_radius);
std::uint32_t tda_probe_ellipsoid_mir(std::uint32_t dim, std::uint32_t count, const double* centers,
                                      const double* frames, const double* profiles, double tolerance,
                                      std::int32_t max_iterations, double* out);
TdaComplexResult tda_complex_from_flat(const std::int32_t* vertices, std::size_t vertices_len,
                                       const std::uint32_t* offsets, std::size_t offsets_len, const double* values,
                                       std::size_t values_len, std::uint32_t keep_inversions);
TdaResult tda_complex_prepare(TdaComplex* complex, std::uint32_t vertices, std::uint32_t facets);
TdaComplexView tda_complex_view(const TdaComplex* complex);
void tda_complex_free(TdaComplex* complex);
void tda_result_free(TdaResult* result);
void tda_error_free(char* error, std::size_t error_len);
}

namespace {

// ---- the old glue (src/persistent_cohomology.cpp at 24595652), verbatim -----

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


/// The old entry point: buildEllipsoidCech of src/persistent_cohomology.cpp
/// at 24595652 (the C++ builder, values halved, the core's explicit complex).
Out cechCpp(const Input& in) {
  Out out;
  guarded(out, [&] {
    tdageom::EllipsoidCechOptions options;
    options.fit = makeEllipsoidOptions(in.points, in.dim, in.k, in.ratio, in.cutoff > 0 ? 2 * in.cutoff : in.cutoff);
    if (in.max_dim < 0) {
      throw std::invalid_argument("maxSimplexDim must be non-negative, got " + std::to_string(in.max_dim));
    }
    options.max_simplex_dimension = in.max_dim;
    tdageom::EllipsoidCechResult complex = tdageom::ellipsoid_cech_complex(in.points, in.dim, options);
    std::vector<std::int32_t> vertices;
    std::vector<std::uint32_t> offsets{0};
    std::vector<double> values;
    for (auto& s : complex.simplices) {
      s.filtration /= 2;
      vertices.insert(vertices.end(), s.vertices.begin(), s.vertices.end());
      offsets.push_back(static_cast<std::uint32_t>(vertices.size()));
      values.push_back(s.filtration);
    }
    TdaComplexResult r = tda_complex_from_flat(vertices.data(), vertices.size(), offsets.data(), offsets.size(),
                                               values.data(), values.size(), 1);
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

Out cechRust(const Input& in) {
  Out out;
  TdaComplexResult r =
      tda_ellipsoid_cech_complex(in.points.data(), in.points.size(), in.dim, in.k, in.ratio, in.max_dim, in.cutoff);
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

/// A cloud of benchmarks/rust_ellipsoid's generator, with this builder's
/// dimension caps (0 to 5) and a cutoff wherever an uncapped run would
/// enumerate millions of candidates.
Input cechCloud(std::uint64_t c, int* category) {
  Input in = randomCloud(c, category);
  Gen g(0x7f4a7c159e3779b9ull ^ (c * 0x94d049bb133111ebull));
  in.max_dim = g.below(6);
  const int n = static_cast<int>(in.points.size()) / in.dim;
  if (in.max_dim >= 3 && n > 14 && !(in.cutoff > 0.0)) {
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (double x : in.points) {
      lo = std::min(lo, x);
      hi = std::max(hi, x);
    }
    in.cutoff = (hi - lo) * g.range(0.02, 0.25);
    if (!(in.cutoff > 0.0)) in.max_dim = 2;
  } else if (in.cutoff > 0.0) {
    in.cutoff *= 0.5;  // a radius, half the Rips-type generator's length
  }
  return in;
}

/// One MIR family: count ellipsoids, their centres, frames and profiles.
struct Family {
  int dim = 2, count = 0, category = 0;
  std::vector<double> centers, frames, profiles;
  double tolerance = 1e-10;
  int iterations = 128;
};

Family randomFamily(std::uint64_t c) {
  Gen g(0x3c6ef372fe94f82bull ^ (c * 0xd6e8feb86659fd93ull));
  Family f;
  f.dim = 2 + static_cast<int>(c % 2);
  f.category = static_cast<int>((c / 2) % 8);
  f.count = c % 997 == 0 ? 17 : (f.category == 7 ? 2 + g.below(7) : 2 + g.below(5));
  if (g.below(20) == 0) f.count = 1;
  const int d = f.dim;
  const double qmax = f.category == 5 ? 1e6 : (g.below(3) == 0 ? 1e3 : 10.0);
  double scale = 1.0, shift = 0.0;
  if (f.category == 3) shift = std::pow(10.0, g.range(6.0, 9.0));
  if (f.category == 4) scale = g.below(2) ? 1e-150 : 1e150;
  std::vector<double> base(3);
  for (int a = 0; a < d; ++a) base[a] = g.range(-1, 1);
  for (int i = 0; i < f.count; ++i) {
    double frame[9];
    rotation(g, d, frame);
    f.frames.insert(f.frames.end(), frame, frame + d * d);
    f.profiles.push_back(1.0);
    for (int a = 1; a < d; ++a) {
      const double q = std::pow(10.0, g.range(0.0, std::log10(qmax)));
      f.profiles.push_back(a == d - 1 || g.below(2) ? 1.0 / q : 1.0);
    }
    // keep the profile descending
    std::sort(f.profiles.end() - d, f.profiles.end(), [](double x, double y) { return x > y; });
    for (int a = 0; a < d; ++a) {
      double x;
      switch (f.category) {
        case 1: x = base[a] + std::pow(10.0, -g.range(8.0, 15.0)) * g.range(-1, 1); break;  // near-coincident
        case 2: x = g.below(3) == 0 ? g.range(-1, 1) : base[a]; break;                         // coincident
        default: x = g.range(-1, 1); break;
      }
      f.centers.push_back(shift + scale * x);
    }
  }
  if (f.category == 6) {
    f.tolerance = 1e-13;
    f.iterations = 400;
  }
  return f;
}

std::uint32_t mirCpp(const Family& f, std::vector<double>& out) {
  std::vector<tdageom::Ellipsoid> es(static_cast<std::size_t>(f.count));
  const int d = f.dim;
  try {
    for (int i = 0; i < f.count; ++i) {
      auto& e = es[static_cast<std::size_t>(i)];
      e.dim = d;
      e.center.assign(f.centers.begin() + i * d, f.centers.begin() + (i + 1) * d);
      e.frame.assign(f.frames.begin() + i * d * d, f.frames.begin() + (i + 1) * d * d);
      e.semi_axes.assign(f.profiles.begin() + i * d, f.profiles.begin() + (i + 1) * d);
      tdageom::finalize_ellipsoid(e);
    }
  } catch (const std::runtime_error&) {
    return 3;
  }
  std::vector<const tdageom::Ellipsoid*> members;
  for (const auto& e : es) members.push_back(&e);
  try {
    const auto m = tdageom::ellipsoid_mir(members, f.tolerance, f.iterations);
    out.assign({m.radius, m.radius_lower, m.radius_upper, m.witness[0], m.witness[1], m.witness[2]});
    out.insert(out.end(), m.weights, m.weights + tdageom::kEllipsoidMirMaxFamily);
    out.insert(out.end(), {double(m.family_size), double(m.iterations), m.converged ? 1.0 : 0.0});
  } catch (const std::invalid_argument&) {
    return 1;
  }
  return 0;
}

int checkFamilies(std::uint64_t families) {
  std::uint64_t same = 0, failures = 0, refused = 0, unconverged = 0, reduced = 0, per_cat[8] = {};
  for (std::uint64_t c = 0; c < families; ++c) {
    const Family f = randomFamily(c);
    std::vector<double> want, got(25);
    const std::uint32_t ws = mirCpp(f, want);
    const std::uint32_t gs = tda_probe_ellipsoid_mir(f.dim, f.count, f.centers.data(), f.frames.data(),
                                                     f.profiles.data(), f.tolerance, f.iterations, got.data());
    if (ws != gs || (ws == 0 && !sameBits(want, got))) {
      if (++failures <= 10) {
        std::printf("family %llu (dim %d, %d members, category %d) differs: status %u/%u\n", (unsigned long long)c,
                    f.dim, f.count, f.category, ws, gs);
      }
      continue;
    }
    ++same;
    ++per_cat[f.category];
    if (ws != 0) ++refused;
    if (ws == 0 && want[24] == 0.0) ++unconverged;
    if (f.count > f.dim + 1) ++reduced;
  }
  std::printf("MIR families: %llu/%llu identical (%llu refused by both, %llu unconverged in both, %llu through the "
              "(d+1)-subset reduction)\n",
              (unsigned long long)same, (unsigned long long)families, (unsigned long long)refused,
              (unsigned long long)unconverged, (unsigned long long)reduced);
  std::printf("by category:");
  for (int i = 0; i < 8; ++i) std::printf(" %d:%llu", i, (unsigned long long)per_cat[i]);
  std::printf("\n");
  return failures == 0 ? 0 : 1;
}

int checkClouds(std::uint64_t clouds) {
  std::uint64_t same = 0, refused = 0, simplices = 0, failures = 0, per_cat[10] = {}, per_dim[6] = {};
  std::uint64_t higher = 0;
  for (std::uint64_t c = 0; c < clouds; ++c) {
    int cat = 0;
    const Input in = cechCloud(c, &cat);
    const Out a = cechCpp(in), b = cechRust(in);
    const std::string diff = compare(a, b);
    if (!diff.empty()) {
      if (++failures <= 10) std::printf("cloud %llu (category %d): %s\n", (unsigned long long)c, cat, diff.c_str());
      continue;
    }
    ++same;
    ++per_cat[cat];
    ++per_dim[in.max_dim];
    if (a.kind != 0) ++refused;
    simplices += a.values.size();
    for (auto dim : a.dims) higher += dim >= 2;
  }
  std::printf("clouds: %llu/%llu identical (%llu refusals), %llu simplices (%llu of dimension 2 or more)\n",
              (unsigned long long)same, (unsigned long long)clouds, (unsigned long long)refused,
              (unsigned long long)simplices, (unsigned long long)higher);
  std::printf("by category:");
  for (int i = 0; i < 10; ++i) std::printf(" %d:%llu", i, (unsigned long long)per_cat[i]);
  std::printf("\nby maxSimplexDim:");
  for (int i = 0; i < 6; ++i) std::printf(" %d:%llu", i, (unsigned long long)per_dim[i]);
  std::printf("\n");
  auto edges = edgeCases();
  for (int md : {-1, 15, 16, 1000}) {
    Input in;
    in.points = {0, 0, 1, 0, 0, 1, 1, 1, 0.5, 0.4};
    in.dim = 2;
    in.k = 3;
    in.ratio = 2.0;
    in.max_dim = md;
    in.cutoff = md == 15 ? 0.8 : 0.0;
    edges.push_back(in);
  }
  std::uint64_t edge_same = 0, edge_refused = 0;
  for (std::size_t i = 0; i < edges.size(); ++i) {
    const Out a = cechCpp(edges[i]);
    const std::string diff = compare(a, cechRust(edges[i]));
    if (!diff.empty()) {
      ++failures;
      std::printf("edge case %zu: %s\n", i, diff.c_str());
    } else {
      ++edge_same;
      if (a.kind != 0) ++edge_refused;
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
  };
  std::vector<Bench> benches;
  Gen g(11);
  Input a;
  a.dim = 2;
  for (int i = 0; i < 2 * 400; ++i) a.points.push_back(g.range(-1, 1));
  a.k = 8;
  a.ratio = 3.0;
  a.max_dim = 3;
  a.cutoff = 0.12;
  benches.push_back({"2D, 400 points, k 8, ratio 3, maxRadius 0.12, maxSimplexDim 3", a});
  Input b;
  b.dim = 3;
  for (int i = 0; i < 3 * 300; ++i) b.points.push_back(g.range(-1, 1));
  b.k = 10;
  b.ratio = 0.0;
  b.max_dim = 3;
  b.cutoff = 0.25;
  benches.push_back({"3D, 300 points, k 10, 'pca', maxRadius 0.25, maxSimplexDim 3", b});
  Input c;
  c.dim = 2;
  for (int i = 0; i < 2 * 60; ++i) c.points.push_back(g.range(-1, 1));
  c.k = 6;
  c.ratio = 5.0;
  c.max_dim = 5;
  c.cutoff = 0.4;
  benches.push_back({"2D, 60 points, k 6, ratio 5, maxRadius 0.4, maxSimplexDim 5 (subset reduction)", c});
  std::printf("| input | simplices | C++ median (s) | Rust median (s) | Rust / C++ |\n|---|---:|---:|---:|---:|\n");
  for (const auto& bench : benches) {
    const Out ref = cechCpp(bench.in);
    const std::string diff = compare(ref, cechRust(bench.in));
    if (!diff.empty()) {
      std::printf("%s: outputs differ (%s); not timed\n", bench.name, diff.c_str());
      return 1;
    }
    std::vector<double> tc, tr;
    for (int r = 0; r < rounds; ++r) {
      auto t0 = std::chrono::steady_clock::now();
      const Out x = cechCpp(bench.in);
      tc.push_back(seconds(t0));
      t0 = std::chrono::steady_clock::now();
      const Out y = cechRust(bench.in);
      tr.push_back(seconds(t0));
      if (x.values.size() != y.values.size()) return 1;
    }
    std::sort(tc.begin(), tc.end());
    std::sort(tr.begin(), tr.end());
    const double mc = tc[tc.size() / 2], mr = tr[tr.size() / 2];
    std::printf("| %s | %zu | %.4f | %.4f | %.2f |\n", bench.name, ref.values.size(), mc, mr, mr / mc);
  }
  // MIR solves alone: 20,000 families of 3 and 4 (the builder's hot loop).
  std::vector<Family> fams;
  for (std::uint64_t i = 0; fams.size() < 20000; ++i) {
    Family f = randomFamily(i);
    if (f.category == 0 && f.count >= 3 && f.count <= 4) fams.push_back(f);
  }
  std::vector<double> tc, tr;
  std::vector<double> buf(25), want;
  for (int r = 0; r < rounds; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    for (const auto& f : fams) mirCpp(f, want);
    tc.push_back(seconds(t0));
    t0 = std::chrono::steady_clock::now();
    for (const auto& f : fams)
      tda_probe_ellipsoid_mir(f.dim, f.count, f.centers.data(), f.frames.data(), f.profiles.data(), f.tolerance,
                              f.iterations, buf.data());
    tr.push_back(seconds(t0));
  }
  std::sort(tc.begin(), tc.end());
  std::sort(tr.begin(), tr.end());
  std::printf("| 20,000 MIR families of 3 and 4 (fit + solve) | - | %.4f | %.4f | %.2f |\n", tc[tc.size() / 2],
              tr[tr.size() / 2], tr[tr.size() / 2] / tc[tc.size() / 2]);
  return 0;
}


// ---- record: the engine-level oracle for the Rust test ---------------------
//
// `differential record <path>` writes test/fixtures/ellipsoid_rust/
// cech_engine.txt: seeded cases of this differential, answered by the C++
// alone, so that rust/tda-core/tests/ellipsoid_cech_engine.rs can replay them
// without it. Every double is written with %.17g (it reads back exactly).
//   mir <dim> <count> <tolerance> <iterations>   then c/f/l (centres, frames,
//       profiles) and either `r` (radius, lower, upper, witness x3, weights
//       x16, family size, iterations, converged) or `! <kind> <message>`
//   cech <dim> <k> <mode 0 fixed 1 pca> <ratio> <tangent> <min_semi_axis>
//       <solver_tolerance> <solver_iterations> <max_filtration> <max_dim>
//       <max_simplices, 0 for none> <mir_tolerance> <mir_iterations>   then
//       `p` (points) and either `n <count> <fnv64>` with, for at most 400
//       simplices, `o`/`v`/`x` (offsets, vertices, values in the header's
//       emission order, before halving), or `! <kind> <message>`
// kinds: 1 invalid_argument, 3 runtime_error.

void put(std::FILE* f, const char* key, const double* v, std::size_t n) {
  std::fprintf(f, "%s", key);
  for (std::size_t i = 0; i < n; ++i) std::fprintf(f, " %.17g", v[i]);
  std::fprintf(f, "\n");
}

/// FNV-1a over (size, vertices, value bits) of every simplex, little endian.
std::uint64_t fnv(const tdageom::EllipsoidCechResult& r) {
  std::uint64_t h = 0xcbf29ce484222325ull;
  auto eat = [&](std::uint64_t x) {
    for (int b = 0; b < 8; ++b) {
      h ^= (x >> (8 * b)) & 0xffu;
      h *= 0x100000001b3ull;
    }
  };
  for (const auto& sx : r.simplices) {
    eat(sx.vertices.size());
    for (int v : sx.vertices) eat(static_cast<std::uint64_t>(v));
    std::uint64_t bits;
    std::memcpy(&bits, &sx.filtration, 8);
    eat(bits);
  }
  return h;
}

void recordMir(std::FILE* f, const Family& fam) {
  std::fprintf(f, "mir %d %d %.17g %d\n", fam.dim, fam.count, fam.tolerance, fam.iterations);
  put(f, "c", fam.centers.data(), fam.centers.size());
  put(f, "f", fam.frames.data(), fam.frames.size());
  put(f, "l", fam.profiles.data(), fam.profiles.size());
  std::vector<tdageom::Ellipsoid> es(static_cast<std::size_t>(fam.count));
  const int d = fam.dim;
  try {
    for (int i = 0; i < fam.count; ++i) {
      auto& e = es[static_cast<std::size_t>(i)];
      e.dim = d;
      e.center.assign(fam.centers.begin() + i * d, fam.centers.begin() + (i + 1) * d);
      e.frame.assign(fam.frames.begin() + i * d * d, fam.frames.begin() + (i + 1) * d * d);
      e.semi_axes.assign(fam.profiles.begin() + i * d, fam.profiles.begin() + (i + 1) * d);
      tdageom::finalize_ellipsoid(e);
    }
    std::vector<const tdageom::Ellipsoid*> members;
    for (const auto& e : es) members.push_back(&e);
    const auto m = tdageom::ellipsoid_mir(members, fam.tolerance, fam.iterations);
    std::vector<double> out{m.radius, m.radius_lower, m.radius_upper, m.witness[0], m.witness[1], m.witness[2]};
    out.insert(out.end(), m.weights, m.weights + tdageom::kEllipsoidMirMaxFamily);
    out.insert(out.end(), {double(m.family_size), double(m.iterations), m.converged ? 1.0 : 0.0});
    put(f, "r", out.data(), out.size());
  } catch (const std::invalid_argument& e) {
    std::fprintf(f, "! 1 %s\n", e.what());
  } catch (const std::runtime_error& e) {
    std::fprintf(f, "! 3 %s\n", e.what());
  }
}

struct EngineCase {
  std::vector<double> points;
  int dim = 2;
  tdageom::EllipsoidCechOptions o;
};

/// Returns the number of simplices (0 on a refusal).
std::size_t recordCech(std::FILE* f, const EngineCase& c, std::size_t max_listed = 400) {
  const auto& fit = c.o.fit;
  std::fprintf(f, "cech %d %d %d %.17g %d %.17g %.17g %d %.17g %d %llu %.17g %d\n", c.dim, fit.neighborhood_size,
               fit.axes_mode == tdageom::EllipsoidAxesMode::FixedRatio ? 0 : 1, fit.axes_ratio, fit.tangent_dimension,
               fit.min_semi_axis, fit.solver_tolerance, fit.solver_max_iterations, fit.max_filtration,
               c.o.max_simplex_dimension,
               (unsigned long long)(c.o.max_simplices == std::numeric_limits<std::size_t>::max() ? 0 : c.o.max_simplices),
               c.o.mir_tolerance, c.o.mir_max_iterations);
  put(f, "p", c.points.data(), c.points.size());
  try {
    const auto r = tdageom::ellipsoid_cech_complex(c.points, c.dim, c.o);
    std::fprintf(f, "n %zu %016llx\n", r.simplices.size(), (unsigned long long)fnv(r));
    if (r.simplices.size() <= max_listed) {
      std::vector<double> offsets{0}, vertices, values;
      for (const auto& sx : r.simplices) {
        for (int v : sx.vertices) vertices.push_back(v);
        offsets.push_back(double(vertices.size()));
        values.push_back(sx.filtration);
      }
      put(f, "o", offsets.data(), offsets.size());
      put(f, "v", vertices.data(), vertices.size());
      put(f, "x", values.data(), values.size());
    }
    return r.simplices.size();
  } catch (const std::invalid_argument& e) {
    std::fprintf(f, "! 1 %s\n", e.what());
  } catch (const std::runtime_error& e) {
    std::fprintf(f, "! 3 %s\n", e.what());
  }
  return 0;
}

/// The entry point's options for a differential input (cutoff doubled).
EngineCase engineCase(const Input& in) {
  EngineCase c;
  c.points = in.points;
  c.dim = in.dim;
  c.o.fit = makeEllipsoidOptions(in.points, in.dim, in.k, in.ratio, in.cutoff > 0 ? 2 * in.cutoff : in.cutoff);
  c.o.max_simplex_dimension = in.max_dim;
  return c;
}

int recordFixture(const char* path) {
  std::FILE* f = std::fopen(path, "w");
  if (!f) return 2;
  std::fprintf(f, "tda-wasm ellipsoidal Cech engine oracle, format 1\n");
  std::fprintf(f, "# Recorded by benchmarks/rust_ellipsoid_cech/differential.cpp (record) from the C++ oracle\n");
  std::fprintf(f, "# test/native/ellipsoid_cech.hpp with musl's hypot; see that file for the format.\n");
  int families = 0, clouds = 0, refusals = 0;
  // MIR families 0..399 of the differential (all eight categories, the
  // (d+1)-subset reduction, 17 members refused at 0 mod 997 is not among them).
  for (std::uint64_t c = 0; c < 400; ++c, ++families) recordMir(f, randomFamily(c));
  {
    Family big = randomFamily(997);  // 17 members: refused
    recordMir(f, big);
    ++families;
  }
  // Whole complexes: the first clouds of the differential up to 20,000
  // simplices, and the clouds on which mutants of the port first differed
  // (snap, backtracking, inheritance test, the NaN normalisation).
  const std::uint64_t pinned[] = {47, 65, 152, 223, 232, 347, 463, 873};
  int unpinned = 0;
  for (std::uint64_t c = 0; c < 1000; ++c) {
    int cat = 0;
    const Input in = cechCloud(c, &cat);
    bool pin = false;
    for (auto p : pinned) pin = pin || p == c;
    Out probe;
    guarded(probe, [&] { (void)makeEllipsoidOptions(in.points, in.dim, in.k, in.ratio, 0.0); });
    if (probe.kind != 0 || in.max_dim < 0) continue;
    // Size first, without writing.
    std::size_t n = 0;
    try {
      n = tdageom::ellipsoid_cech_complex(in.points, in.dim, engineCase(in).o).simplices.size();
    } catch (...) {
    }
    if (!pin && (unpinned >= 150 || n > 20000)) continue;
    if (!pin) ++unpinned;
    std::fprintf(f, "# cloud %llu of the differential (category %d)\n", (unsigned long long)c, cat);
    recordCech(f, engineCase(in));
    ++clouds;
  }
  // Raw engine calls the module never makes: options the glue fixes, and the
  // refusals behind them.
  EngineCase base;
  base.points = {0, 0, 1, 0, 0, 1, 1, 1, 0.5, 0.4, 0.2, 0.9};
  base.o.fit.neighborhood_size = 3;
  base.o.max_simplex_dimension = 3;
  auto with = [&](auto&& edit) {
    EngineCase c = base;
    edit(c);
    if (recordCech(f, c) == 0) ++refusals;
    ++clouds;
  };
  with([](EngineCase&) {});
  with([](EngineCase& c) { c.o.max_simplices = 5; });   // budget after the vertices
  with([](EngineCase& c) { c.o.max_simplices = 6; });   // budget after the edges
  with([](EngineCase& c) { c.o.max_simplices = 16; });  // budget among the triangles
  with([](EngineCase& c) { c.o.max_simplex_dimension = -1; });
  with([](EngineCase& c) { c.o.max_simplex_dimension = 16; });
  with([](EngineCase& c) { c.o.mir_tolerance = 0.0; });
  with([](EngineCase& c) { c.o.mir_tolerance = std::numeric_limits<double>::quiet_NaN(); });
  with([](EngineCase& c) { c.o.mir_max_iterations = 0; });
  with([](EngineCase& c) { c.o.mir_tolerance = 1e-3; });
  with([](EngineCase& c) { c.o.mir_max_iterations = 1; });
  with([](EngineCase& c) { c.o.mir_max_iterations = 3; c.o.mir_tolerance = 1e-14; });
  with([](EngineCase& c) { c.o.fit.max_filtration = 1.2; });
  with([](EngineCase& c) { c.o.fit.tangent_dimension = 2; });
  with([](EngineCase& c) { c.o.fit.tangent_dimension = 3; });
  with([](EngineCase& c) { c.o.fit.min_semi_axis = 0.0; });
  with([](EngineCase& c) { c.o.fit.min_semi_axis = 0.5; c.o.fit.axes_mode = tdageom::EllipsoidAxesMode::PcaSingularValues; });
  with([](EngineCase& c) { c.o.fit.solver_tolerance = 0.0; });
  with([](EngineCase& c) { c.o.fit.solver_tolerance = 1e-12; c.o.fit.solver_max_iterations = 3; });
  with([](EngineCase& c) { c.o.fit.solver_max_iterations = 0; });
  with([](EngineCase& c) { c.o.fit.neighborhood_size = 1; });
  with([](EngineCase& c) { c.o.fit.axes_ratio = 0.5; });
  with([](EngineCase& c) { c.dim = 4; c.points.resize(12); });
  with([](EngineCase& c) { c.points.pop_back(); });
  with([](EngineCase& c) { c.points[3] = std::numeric_limits<double>::infinity(); });
  // MIR refusals: an empty family, 17 members (above), a zero tolerance, no
  // iterations; every one with the C++ text.
  Family two = randomFamily(1);
  for (auto edit : {0, 1, 2}) {
    Family g = two;
    if (edit == 0) {
      g.count = 0;
      g.centers.clear();
      g.frames.clear();
      g.profiles.clear();
    }
    if (edit == 1) g.tolerance = 0.0;
    if (edit == 2) g.iterations = 0;
    recordMir(f, g);
    ++families;
  }
  std::fclose(f);
  std::printf("recorded %d MIR families and %d complexes (%d refused raw engine calls) to %s\n", families, clouds, refusals,
              path);
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "check";
  if (mode == "check") {
    const auto families = argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 100000ull;
    const auto clouds = argc > 3 ? std::strtoull(argv[3], nullptr, 10) : 10000ull;
    const int a = checkFamilies(families);
    const int b = checkClouds(clouds);
    std::printf("%s\n", a == 0 && b == 0 ? "ALL IDENTICAL" : "DIFFERENCES FOUND");
    return a | b;
  }
  if (mode == "time") return timeMode(argc > 2 ? std::atoi(argv[2]) : 11);
  if (mode == "record" && argc > 2) return recordFixture(argv[2]);
  std::fprintf(stderr, "usage: %s check [families] [clouds] | time [rounds] | record <path>\n", argv[0]);
  return 2;
}
