// Native differential and timing harness for the Rust box filtration
// (rust/tda-core/src/boxes.rs, through the C ABI of
// rust/tda-core-c/src/boxes.rs, linked as a static library) against the C++
// builder it replaced (test/native/box_filtration.hpp, until 2026-10-15
// src/geom/box_filtration.hpp), in one process on the same inputs.
//
//   benchmarks/rust_box/run.sh [cases] [rounds]   # builds, then both modes
//   build/differential check [cases]               # agreement (default 100000)
//   build/differential time [rounds]                # alternating-round timings
//   build/differential record <per category> <file> # the committed engine fixture
//
// The C++ side is the module's old path: box_filtration() asked for the
// 1-skeleton, its edges handed to the Rust core's flag builder
// (tda_complex_flag_edges), as buildBox did. The Rust side is
// tda_box_filtration, the module's new path. Compared: every box of every
// step, every count and diagnostic, the complex in its documented order
// (dimensions, values, offsets, vertices), and every refusal's kind
// (invalid_argument / length_error) and message. "Identical" means every
// double as a bit pattern.
#include "../../test/native/box_filtration.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <random>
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
struct TdaBuilt {
  TdaComplex* complex;
  TdaResult extra;
};
TdaBuilt tda_box_filtration(const double* points, std::size_t len, std::int32_t dimension, double step_size,
                            double alpha, std::int32_t max_steps, std::int32_t max_simplex_dim,
                            std::uint32_t keep_extents);
TdaComplexResult tda_complex_flag_edges(std::uint32_t n, const std::uint32_t* u, const std::uint32_t* v,
                                        const double* w, std::size_t m, std::uint32_t max_dim);
TdaResult tda_complex_prepare(TdaComplex* complex, std::uint32_t vertices, std::uint32_t facets);
TdaComplexView tda_complex_view(const TdaComplex* complex);
void tda_complex_free(TdaComplex* complex);
void tda_result_free(TdaResult* result);
void tda_error_free(char* error, std::size_t error_len);
}

namespace {

struct Input {
  std::vector<double> points;
  int dim = 2;
  double step = 1.0;
  double alpha = 0.5;
  int max_steps = 0;
  int max_dim = 2;
  bool keep = false;
};

struct Out {
  int kind = 0;  // 0 ok, 1 invalid_argument, 2 length_error, 3 other
  std::string error;
  std::vector<double> numbers;  // dimension .. numIterationCapHits
  std::vector<double> extents;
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

/// The old module's path: the C++ builder for the edges, the core's flag builder.
Out viaCpp(const Input& in) {
  Out out;
  try {
    tdageom::BoxFiltrationResult info = tdageom::box_filtration(
        in.points, in.dim, in.step, in.alpha, in.max_steps, std::min(in.max_dim, 1));
    std::vector<std::uint32_t> u, v;
    std::vector<double> w;
    for (const auto& s : info.simplices) {
      if (s.vertices.size() != 2) continue;
      u.push_back(static_cast<std::uint32_t>(s.vertices[0]));
      v.push_back(static_cast<std::uint32_t>(s.vertices[1]));
      w.push_back(s.filtration);
    }
    TdaComplexResult r = tda_complex_flag_edges(static_cast<std::uint32_t>(info.num_boxes), u.data(), v.data(),
                                                w.data(), w.size(), static_cast<std::uint32_t>(in.max_dim));
    if (r.status != 0) {
      out.kind = static_cast<int>(r.status);
      out.error.assign(r.error, r.error_len);
      tda_error_free(r.error, r.error_len);
      return out;
    }
    readComplex(r.complex, out);
    tda_complex_free(r.complex);
    out.numbers = {double(info.dimension), double(info.num_boxes), double(info.num_steps), info.step_size,
                   info.alpha, double(info.max_birth_step), double(info.num_edges),
                   double(info.num_expansions), double(info.num_descent_steps),
                   double(info.num_iteration_cap_hits)};
    if (in.keep) out.extents = info.box_extents;
  } catch (const std::invalid_argument& e) {
    out.kind = 1;
    out.error = e.what();
  } catch (const std::length_error& e) {
    out.kind = 2;
    out.error = e.what();
  } catch (const std::exception& e) {
    out.kind = 3;
    out.error = e.what();
  }
  return out;
}

/// The new module's path.
Out viaRust(const Input& in) {
  Out out;
  TdaBuilt b = tda_box_filtration(in.points.data(), in.points.size(), in.dim, in.step, in.alpha, in.max_steps,
                                  in.max_dim, in.keep ? 1 : 0);
  if (b.extra.status != 0) {
    out.kind = static_cast<int>(b.extra.status);
    out.error.assign(b.extra.error, b.extra.error_len);
    tda_result_free(&b.extra);
    return out;
  }
  readComplex(b.complex, out);
  tda_complex_free(b.complex);
  // `extra`: the box extents (when kept), then the 10 numbers.
  out.numbers.assign(b.extra.data + (b.extra.len - 10), b.extra.data + b.extra.len);
  out.extents.assign(b.extra.data, b.extra.data + (b.extra.len - 10));
  tda_result_free(&b.extra);
  return out;
}

bool sameBits(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

/// Empty when identical, else what differs.
std::string compare(const Out& a, const Out& b) {
  if (a.kind != b.kind || a.error != b.error) {
    return "refusal: C++ " + std::to_string(a.kind) + " '" + a.error + "', Rust " + std::to_string(b.kind) +
           " '" + b.error + "'";
  }
  if (!sameBits(a.numbers, b.numbers)) return "numbers";
  if (!sameBits(a.extents, b.extents)) return "box extents";
  if (a.dims != b.dims) return "dimensions";
  if (!sameBits(a.values, b.values)) return "values";
  if (a.offsets != b.offsets) return "offsets";
  if (a.vertices != b.vertices) return "vertices";
  return "";
}

// ---- inputs ------------------------------------------------------------------

constexpr double kSpecialAlpha[] = {0.0, 0.1, 0.25, 1.0 / 3.0, 0.4, 0.5, 0.55, 0.6, 2.0 / 3.0, 0.7, 0.75, 0.9, 1.0};

struct Gen {
  std::mt19937_64 rng;
  explicit Gen(std::uint64_t seed) : rng(seed) {}
  double unit() { return std::uniform_real_distribution<double>(0.0, 1.0)(rng); }
  double range(double lo, double hi) { return lo + (hi - lo) * unit(); }
  int below(int n) { return static_cast<int>(rng() % static_cast<std::uint64_t>(n)); }
};

double extentOf(const std::vector<double>& p, int dim) {
  double lo = std::numeric_limits<double>::infinity(), hi = -lo, best = 0.0;
  for (int i = 0; i < dim; ++i) {
    lo = std::numeric_limits<double>::infinity();
    hi = -lo;
    for (std::size_t k = static_cast<std::size_t>(i); k < p.size(); k += static_cast<std::size_t>(dim)) {
      lo = std::min(lo, p[k]);
      hi = std::max(hi, p[k]);
    }
    if (hi - lo > best) best = hi - lo;
  }
  return best;
}

/// Case `c` of the random corpus: a category by c % 10, then the options.
Input randomCase(std::uint64_t c, int* category) {
  Gen g(0x9e3779b97f4a7c15ull ^ (c * 0xbf58476d1ce4e5b9ull));
  Input in;
  const int cat = static_cast<int>(c % 10);
  *category = cat;
  in.dim = (cat == 1 || cat == 3) ? 3 : (cat == 2 ? 2 : 2 + g.below(2));
  int n = 2 + g.below(cat == 1 || cat == 3 ? 24 : 36);
  auto& p = in.points;
  switch (cat) {
    case 0:
    case 1: {
      const double s = std::pow(10.0, g.range(-3.0, 3.0));
      for (int i = 0; i < n * in.dim; ++i) p.push_back(s * g.range(-1.0, 1.0));
      break;
    }
    case 2:
    case 3: {  // integer grids: tied distances, tied breakpoints
      const int side = in.dim == 2 ? 2 + g.below(6) : 2 + g.below(3);
      const double spacing = g.below(2) ? 1.0 : 0.25;
      for (int i = 0; i < side; ++i)
        for (int j = 0; j < side; ++j) {
          if (in.dim == 2) {
            p.push_back(i * spacing);
            p.push_back(j * spacing);
          } else {
            for (int k = 0; k < side; ++k) {
              p.push_back(i * spacing);
              p.push_back(j * spacing);
              p.push_back(k * spacing);
            }
          }
        }
      break;
    }
    case 4: {  // duplicates
      for (int i = 0; i < n; ++i) {
        std::vector<double> row;
        for (int d = 0; d < in.dim; ++d) row.push_back(g.range(-1.0, 1.0));
        const int copies = 1 + g.below(3);
        for (int k = 0; k < copies; ++k) p.insert(p.end(), row.begin(), row.end());
      }
      break;
    }
    case 5: {  // collinear, on an axis or a random direction
      std::vector<double> dir(static_cast<std::size_t>(in.dim));
      for (auto& x : dir) x = g.below(3) == 0 ? 0.0 : g.range(-1.0, 1.0);
      if (g.below(2)) {
        std::fill(dir.begin(), dir.end(), 0.0);
        dir[static_cast<std::size_t>(g.below(in.dim))] = 1.0;
      }
      for (int i = 0; i < n; ++i) {
        const double t = g.below(2) ? double(i) : g.range(-3.0, 3.0);
        for (int d = 0; d < in.dim; ++d) p.push_back(t * dir[static_cast<std::size_t>(d)]);
      }
      break;
    }
    case 6: {  // far from the origin
      const double off = std::pow(10.0, g.range(6.0, 12.0)), s = std::pow(10.0, g.range(-2.0, 1.0));
      for (int i = 0; i < n * in.dim; ++i) p.push_back(off + s * g.range(-1.0, 1.0));
      break;
    }
    case 7: {  // extreme scales
      const double s = g.below(2) ? 1e-200 : 1e150;
      for (int i = 0; i < n * in.dim; ++i) p.push_back(s * g.range(-1.0, 1.0));
      break;
    }
    case 8: {  // clusters and outliers
      const int k = 1 + g.below(4);
      std::vector<double> centres;
      for (int i = 0; i < k * in.dim; ++i) centres.push_back(g.range(-5.0, 5.0));
      for (int i = 0; i < n; ++i) {
        const int c0 = g.below(k);
        const double spread = g.below(5) == 0 ? 3.0 : 0.2;
        for (int d = 0; d < in.dim; ++d)
          p.push_back(centres[static_cast<std::size_t>(c0 * in.dim + d)] + spread * g.range(-1.0, 1.0));
      }
      break;
    }
    default: {  // 0 to 3 points, coincident or not
      n = g.below(4);
      const bool same = g.below(2);
      std::vector<double> row;
      for (int d = 0; d < in.dim; ++d) row.push_back(g.range(-1.0, 1.0));
      for (int i = 0; i < n; ++i) {
        if (same) p.insert(p.end(), row.begin(), row.end());
        else
          for (int d = 0; d < in.dim; ++d) p.push_back(g.range(-1.0, 1.0));
      }
      break;
    }
  }
  const double extent = extentOf(p, in.dim);
  const int target = 1 + g.below(cat == 1 || cat == 3 ? 12 : 22);
  in.step = extent > 0.0 ? extent / (target + g.range(-0.5, 0.5)) : g.range(0.1, 2.0);
  if (cat == 2 || cat == 3) in.step = (g.below(2) ? 0.25 : 1.0 / (1 + g.below(4))) * p[static_cast<std::size_t>(2 * in.dim - 1)];
  if (!(in.step > 0.0) || !std::isfinite(in.step)) in.step = 0.5;
  in.alpha = g.below(2) ? kSpecialAlpha[g.below(13)] : g.unit();
  in.max_steps = g.below(10) < 3 ? 1 + g.below(target + 2) : 0;
  in.max_dim = g.below(4);
  in.keep = g.below(2);
  return in;
}

/// The engine's refusals and the inputs at the edges of its rules.
std::vector<Input> edgeCases() {
  std::vector<Input> out;
  auto add = [&](std::vector<double> p, int dim, double step, double alpha, int max_steps, int max_dim) {
    Input in;
    in.points = std::move(p);
    in.dim = dim;
    in.step = step;
    in.alpha = alpha;
    in.max_steps = max_steps;
    in.max_dim = max_dim;
    in.keep = true;
    out.push_back(in);
  };
  const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
  const std::vector<double> two{0.0, 0.0, 1.0, 0.0};
  for (int dim : {0, 1, 4, -1}) add(two, dim, 0.5, 0.5, 0, 2);
  for (double step : {0.0, -1.0, nan, inf, -inf, 5e-324}) add(two, 2, step, 0.5, 0, 2);
  for (double alpha : {-0.1, 1.1, nan, -0.0}) add(two, 2, 0.5, alpha, 0, 2);
  add(two, 2, 0.5, 0.5, 0, -1);
  add({0.0, 0.0, 1.0}, 2, 0.5, 0.5, 0, 2);
  add({0.0, 0.0, 1.0, nan}, 2, 0.5, 0.5, 0, 2);
  add({0.0, 0.0, inf, 1.0}, 2, 0.5, 0.5, 0, 2);
  add({0.0, 0.0, 1e300, 0.0}, 2, 1e-300, 0.5, 0, 2);       // extent / step overflows
  add(two, 2, 1e-10, 0.5, 0, 1);                           // m past int
  add(two, 2, 1e-10, 0.5, 3, 1);                           // capped below it
  add(two, 2, 1.0 / 2147483646.5, 0.5, 2, 1);              // m = 2^31 - 1, capped
  add(two, 2, 1.0 / 2147483647.5, 0.5, 0, 1);              // m = 2^31
  add(two, 2, 4.7e-10, 0.5, 0, 1);                         // boxes past 2^28 - 1
  add(two, 2, 2.5e-8, 0.5, 0, 1);
  add({}, 2, 0.5, 0.5, 0, 2);
  add({}, 3, 0.5, 0.5, 0, 2);
  add({1.0, 2.0}, 2, 0.5, 0.5, 0, 2);
  add({1.0, 2.0, 1.0, 2.0}, 2, 0.5, 0.5, 0, 2);
  add(two, 2, 0.5, 0.5, 0, 0);
  add(two, 2, 0.5, 1.0, 0, 7);
  return out;
}

int check(std::uint64_t cases) {
  std::uint64_t identical = 0, refusals = 0, simplices = 0, extents = 0, capped = 0, failures = 0;
  std::uint64_t per_cat[10] = {}, cap_hits = 0, cap_hits_cat[10] = {};
  for (std::uint64_t c = 0; c < cases; ++c) {
    int cat = 0;
    const Input in = randomCase(c, &cat);
    const Out a = viaCpp(in), b = viaRust(in);
    const std::string diff = compare(a, b);
    if (!diff.empty()) {
      if (++failures <= 40) std::printf("case %llu (category %d): %s\n", (unsigned long long)c, cat, diff.c_str());
      continue;
    }
    ++identical;
    ++per_cat[cat];
    if (a.kind != 0) ++refusals;
    simplices += a.values.size();
    extents += a.extents.size();
    if (in.max_steps > 0) ++capped;
    if (a.kind == 0 && a.numbers[9] != 0.0) {
      ++cap_hits;
      ++cap_hits_cat[cat];
    }
  }
  std::printf("random: %llu/%llu identical (%llu refusals), %llu simplices, %llu box coordinates, %llu with a step "
              "cap, %llu with iteration-cap hits\n",
              (unsigned long long)identical, (unsigned long long)cases, (unsigned long long)refusals,
              (unsigned long long)simplices, (unsigned long long)extents, (unsigned long long)capped,
              (unsigned long long)cap_hits);
  std::printf("by category:");
  for (int i = 0; i < 10; ++i) std::printf(" %d:%llu", i, (unsigned long long)per_cat[i]);
  std::printf("\niteration-cap hits by category:");
  for (int i = 0; i < 10; ++i) std::printf(" %d:%llu", i, (unsigned long long)cap_hits_cat[i]);
  std::printf("\n");
  std::uint64_t edge_ok = 0, edge_refused = 0;
  const auto edges = edgeCases();
  for (std::size_t i = 0; i < edges.size(); ++i) {
    const Out a = viaCpp(edges[i]), b = viaRust(edges[i]);
    const std::string diff = compare(a, b);
    if (!diff.empty()) {
      ++failures;
      std::printf("edge case %zu: %s\n", i, diff.c_str());
    } else {
      ++edge_ok;
      if (a.kind != 0) ++edge_refused;
    }
  }
  std::printf("edge cases: %llu/%zu identical (%llu refusals)\n", (unsigned long long)edge_ok, edges.size(),
              (unsigned long long)edge_refused);
  std::printf("%s\n", failures == 0 ? "ALL IDENTICAL" : "DIFFERENCES FOUND");
  return failures == 0 ? 0 : 1;
}

// ---- timing ------------------------------------------------------------------

double seconds(const std::chrono::steady_clock::time_point& t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

int timeMode(int rounds) {
  struct Bench {
    const char* name;
    Input in;
  };
  std::vector<Bench> benches;
  {
    Gen g(7);
    Input a;
    a.dim = 2;
    for (int i = 0; i < 2 * 400; ++i) a.points.push_back(g.range(-1.0, 1.0));
    a.step = 2.0 / 12.5;
    a.alpha = 0.5;
    a.max_dim = 2;
    benches.push_back({"uniform 2D, 400 points, 13 steps, growth 0.5", a});
    Input b;
    b.dim = 3;
    for (int i = 0; i < 3 * 150; ++i) b.points.push_back(g.range(-1.0, 1.0));
    b.step = 2.0 / 10.5;
    b.alpha = 0.6;
    b.max_dim = 2;
    benches.push_back({"uniform 3D, 150 points, 11 steps, growth 0.6", b});
    Input c;
    c.dim = 2;
    for (int i = 0; i < 20; ++i)
      for (int j = 0; j < 20; ++j) {
        c.points.push_back(i);
        c.points.push_back(j);
      }
    c.step = 1.0;
    c.alpha = 0.5;
    c.max_dim = 2;
    c.max_steps = 8;
    benches.push_back({"grid 20 x 20, 8 steps, growth 0.5", c});
  }
  std::printf("| input | C++ median (s) | Rust median (s) | Rust / C++ |\n|---|---:|---:|---:|\n");
  for (const auto& bench : benches) {
    const Out a = viaCpp(bench.in), b = viaRust(bench.in);
    const std::string diff = compare(a, b);
    if (!diff.empty()) {
      std::printf("%s: outputs differ (%s); not timed\n", bench.name, diff.c_str());
      return 1;
    }
    std::vector<double> tc, tr;
    for (int r = 0; r < rounds; ++r) {
      auto t0 = std::chrono::steady_clock::now();
      const Out x = viaCpp(bench.in);
      tc.push_back(seconds(t0));
      t0 = std::chrono::steady_clock::now();
      const Out y = viaRust(bench.in);
      tr.push_back(seconds(t0));
      if (x.values.size() != y.values.size()) return 1;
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
/// (rust/tda-core/tests/box_engine_fixtures.rs) hashes them: the 10 numbers,
/// the box extents and the complex's values (doubles as their little-endian
/// IEEE bits), then its offsets (u32) and vertices (i32).
std::uint64_t fnv(const Out& o) {
  std::uint64_t h = 0xcbf29ce484222325ull;
  auto bytes = [&](const void* p, std::size_t n) {
    const auto* b = static_cast<const unsigned char*>(p);
    for (std::size_t i = 0; i < n; ++i) {
      h ^= b[i];
      h *= 0x100000001b3ull;
    }
  };
  for (const auto* v : {&o.numbers, &o.extents, &o.values}) bytes(v->data(), v->size() * sizeof(double));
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

/// Writes `out`: the first `per` random cases of each category (with the
/// simplex cap lowered to 1 and the boxes kept, so that the file stays small
/// and every growth step is in the hash) and every edge case, each with the
/// C++'s outputs: a hash of all of them and a few counts, or the refusal's
/// kind and text. For the Rust replay without the C++ (review 17, B2, B3).
int record(std::uint64_t per, const char* path) {
  std::FILE* f = std::fopen(path, "w");
  if (!f) return 2;
  std::fprintf(f, "tda-wasm box engine cases, format 1\n");
  std::fprintf(f, "# Recorded by benchmarks/rust_box/differential.cpp (record %llu) from the C++ builder\n",
               (unsigned long long)per);
  std::fprintf(f, "# test/native/box_filtration.hpp, its edges through the core's flag builder (the module's old\n");
  std::fprintf(f, "# path). Per case: d, args (step, growth, maxSteps, maxSimplexDim, keep), points, then\n");
  std::fprintf(f, "# `ok <fnv-1a 64 of the outputs> <numSteps> <numEdges> <iterationCapHits> <simplices>` or\n");
  std::fprintf(f, "# `error <invalid|toolarge> <message>`. Never edit; append cases with a new tag.\n");
  std::uint64_t taken[10] = {}, written = 0;
  auto write = [&](const std::string& name, const Input& in) {
    const Out o = viaCpp(in);
    std::fprintf(f, "case %s\nd %d\nargs %s %s %d %d %d\npoints", name.c_str(), in.dim, num(in.step).c_str(),
                 num(in.alpha).c_str(), in.max_steps, in.max_dim, in.keep ? 1 : 0);
    for (double x : in.points) std::fprintf(f, " %s", num(x).c_str());
    std::fprintf(f, "\n");
    if (o.kind != 0) {
      std::fprintf(f, "error %s %s\n", o.kind == 1 ? "invalid" : "toolarge", o.error.c_str());
    } else {
      std::fprintf(f, "ok %016llx %.0f %.0f %.0f %zu\n", (unsigned long long)fnv(o), o.numbers[2], o.numbers[6],
                   o.numbers[9], o.values.size());
    }
    ++written;
  };
  const std::uint64_t wanted = 10 * per;
  for (std::uint64_t c = 0;; ++c) {
    if (taken[0] + taken[1] + taken[2] + taken[3] + taken[4] + taken[5] + taken[6] + taken[7] + taken[8] +
            taken[9] >= wanted)
      break;
    int cat = 0;
    Input in = randomCase(c, &cat);
    if (taken[cat] >= per) continue;
    ++taken[cat];
    in.max_dim = std::min(in.max_dim, 1);
    in.keep = true;
    write("random_" + std::to_string(c), in);
  }
  const auto edges = edgeCases();
  for (std::size_t i = 0; i < edges.size(); ++i) write("edge_" + std::to_string(i), edges[i]);
  std::fclose(f);
  std::printf("recorded %llu cases to %s\n", (unsigned long long)written, path);
  return 0;
}


/// Appends random cases `cases` (by index, transformed as `record` does) to
/// the fixture `path`, named `<tag>_<index>`: cases chosen because they tell
/// a threshold's mutant from the C++ (see RESULTS.md).
int append(const char* path, const char* tag, const std::vector<std::uint64_t>& cases) {
  std::FILE* f = std::fopen(path, "a");
  if (!f) return 2;
  for (std::uint64_t c : cases) {
    int cat = 0;
    Input in = randomCase(c, &cat);
    in.max_dim = std::min(in.max_dim, 1);
    in.keep = true;
    const Out o = viaCpp(in);
    std::fprintf(f, "case %s_%llu\nd %d\nargs %s %s %d %d %d\npoints", tag, (unsigned long long)c, in.dim,
                 num(in.step).c_str(), num(in.alpha).c_str(), in.max_steps, in.max_dim, in.keep ? 1 : 0);
    for (double x : in.points) std::fprintf(f, " %s", num(x).c_str());
    std::fprintf(f, "\n");
    if (o.kind != 0) std::fprintf(f, "error %s %s\n", o.kind == 1 ? "invalid" : "toolarge", o.error.c_str());
    else
      std::fprintf(f, "ok %016llx %.0f %.0f %.0f %zu\n", (unsigned long long)fnv(o), o.numbers[2], o.numbers[6],
                   o.numbers[9], o.values.size());
  }
  std::fclose(f);
  std::printf("appended %zu cases to %s\n", cases.size(), path);
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "check";
  if (mode == "check") return check(argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 100000);
  if (mode == "time") return timeMode(argc > 2 ? std::atoi(argv[2]) : 11);
  if (mode == "record" && argc > 3) return record(std::strtoull(argv[2], nullptr, 10), argv[3]);
  if (mode == "append" && argc > 4) {
    std::vector<std::uint64_t> cases;
    for (int i = 4; i < argc; ++i) cases.push_back(std::strtoull(argv[i], nullptr, 10));
    return append(argv[2], argv[3], cases);
  }
  std::fprintf(stderr, "usage: %s check [cases] | time [rounds] | record <per category> <file>\n", argv[0]);
  return 2;
}
