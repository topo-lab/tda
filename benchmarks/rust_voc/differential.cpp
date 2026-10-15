// Native differential and timing harness for the Rust volume-optimal cycles
// (rust/tda-core/src/voc, through the C ABI of rust/tda-core-c/src/voc.rs,
// linked as a static library) against the C++ engine they replaced
// (test/native/volume_optimal_cycle.hpp, until 2026-10-15
// src/geom/volume_optimal_cycle.hpp) and, on every tenth complex, against the
// older frozen engine (test/native/volume_optimal_reference.hpp), in one
// process on the same arrays. Ported from the spike of report 04
// (research/rust-port-2026-10/04-voc-mapper-leftovers.md, branch
// spike/rust-voc).
//
//   benchmarks/rust_voc/run.sh [cases] [rounds]   # builds, then both modes
//   build/differential check [cases]               # agreement (default 10000)
//   build/differential time [rounds]                # alternating-round timings
//
// check: `cases` random weighted alpha filtrations (3D and planar, 4..300
// points, a fifth with random weights, half shuffled, half of those with
// reversed vertex lists), each compared on every pair, at minPersistence =
// the median persistence (the C++ output filtered by death - birth > it), and
// on single-pair queries (exact, inside and outside the 1e-9 tolerance,
// absent); then a tie-heavy set (alpha values rounded up to 1/8, and grid
// triangulations with values on a 1/8 grid) and the refusals of
// test/native/test_volume_optimal_fast.cpp. Everything must be identical:
// every double as a bit pattern, every id, every order, every message.
#include "../../test/native/alpha_complex.hpp"
#include "../../test/native/volume_optimal_cycle.hpp"
#include "../../test/native/volume_optimal_reference.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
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
TdaResult tda_volume_optimal_cycles(const int* vertices, std::size_t n_vertices, const std::uint32_t* offsets,
                                    std::size_t n_offsets, const double* filtrations, std::size_t n, int ambient_dim,
                                    std::uint32_t single, double birth, double death, double min_persistence);
void tda_result_free(TdaResult* result);
}

namespace {

struct Flat {
  std::string name;
  std::vector<int> vertices;
  std::vector<std::uint32_t> offsets{0};
  std::vector<double> values;
  int ambient = 0;
  void add(const std::vector<int>& v, double f) {
    vertices.insert(vertices.end(), v.begin(), v.end());
    offsets.push_back(std::uint32_t(vertices.size()));
    values.push_back(f);
  }
  tdageom::FlatComplexView view() const {
    return {vertices.data(), offsets.data(), values.data(), values.size()};
  }
};

// A batch from either side, as plain vectors.
struct Out {
  std::string error;
  std::vector<double> birth, death;
  std::vector<std::uint8_t> found;
  std::vector<std::uint32_t> vo, bo, co;
  std::vector<std::int32_t> vv, bv, cv;
};

Out run_rust(const Flat& c, bool single, double birth, double death, double min_persistence = 0) {
  Out o;
  TdaResult r = tda_volume_optimal_cycles(c.vertices.data(), c.vertices.size(), c.offsets.data(), c.offsets.size(),
                                          c.values.data(), c.values.size(), c.ambient, single ? 1 : 0, birth, death,
                                          min_persistence);
  if (r.status != 0) {
    o.error.assign(r.error, r.error_len);
    tda_result_free(&r);
    return o;
  }
  const double* p = r.data;
  const std::size_t count = std::size_t(p[0]), vrows = std::size_t(p[1]), brows = std::size_t(p[2]),
                    cn = std::size_t(p[3]);
  p += 4;
  const auto take = [&p](auto& out, std::size_t n) {
    using T = typename std::decay_t<decltype(out)>::value_type;
    out.resize(n);
    for (std::size_t i = 0; i < n; ++i) out[i] = static_cast<T>(p[i]);
    p += n;
  };
  o.birth.assign(p, p + count);
  p += count;
  o.death.assign(p, p + count);
  p += count;
  take(o.found, count);
  take(o.vo, count + 1);
  take(o.vv, vrows * std::size_t(c.ambient + 1));
  take(o.bo, count + 1);
  take(o.bv, brows * std::size_t(c.ambient));
  take(o.co, count + 1);
  take(o.cv, cn);
  if (std::size_t(p - r.data) != r.len) o.error = "malformed packed output";
  tda_result_free(&r);
  return o;
}

// The frozen pre-2026-10-05 engine, as flat arrays.
Out run_reference(const Flat& c, bool single, double birth, double death) {
  Out o;
  try {
    std::vector<std::vector<int>> simplices;
    for (std::size_t i = 0; i + 1 < c.offsets.size(); ++i)
      simplices.emplace_back(c.vertices.begin() + c.offsets[i], c.vertices.begin() + c.offsets[i + 1]);
    std::vector<volume_optimal_reference::VolumeOptimalCycleResult> rs;
    if (single) {
      rs.push_back(volume_optimal_reference::compute_volume_optimal_cycle_merge_tree(simplices, c.values, c.ambient,
                                                                                     birth, death));
    } else {
      rs = volume_optimal_reference::compute_volume_optimal_cycles_merge_tree(simplices, c.values, c.ambient);
    }
    o.vo = o.bo = o.co = {0};
    for (const auto& r : rs) {
      o.birth.push_back(r.birth);
      o.death.push_back(r.death);
      o.found.push_back(r.found ? 1 : 0);
      for (const auto& s : r.volume_simplices) o.vv.insert(o.vv.end(), s.begin(), s.end());
      o.vo.push_back(o.vo.back() + std::uint32_t(r.volume_simplices.size()));
      for (const auto& s : r.cycle_simplices) o.bv.insert(o.bv.end(), s.begin(), s.end());
      o.bo.push_back(o.bo.back() + std::uint32_t(r.cycle_simplices.size()));
      o.cv.insert(o.cv.end(), r.cycle_vertices.begin(), r.cycle_vertices.end());
      o.co.push_back(std::uint32_t(o.cv.size()));
    }
  } catch (const std::exception& e) {
    o = Out{};
    o.error = e.what();
  }
  return o;
}

// The all-pairs output without the results of persistence <= min.
Out filtered(const Out& a, int ambient, double min) {
  Out o;
  o.error = a.error;
  o.vo = o.bo = o.co = {0};
  const std::size_t vw = std::size_t(ambient) + 1, bw = std::size_t(ambient);
  for (std::size_t i = 0; i < a.birth.size(); ++i) {
    if (!(a.death[i] - a.birth[i] > min)) continue;
    o.birth.push_back(a.birth[i]);
    o.death.push_back(a.death[i]);
    o.found.push_back(a.found[i]);
    o.vv.insert(o.vv.end(), a.vv.begin() + std::ptrdiff_t(a.vo[i] * vw), a.vv.begin() + std::ptrdiff_t(a.vo[i + 1] * vw));
    o.vo.push_back(o.vo.back() + (a.vo[i + 1] - a.vo[i]));
    o.bv.insert(o.bv.end(), a.bv.begin() + std::ptrdiff_t(a.bo[i] * bw), a.bv.begin() + std::ptrdiff_t(a.bo[i + 1] * bw));
    o.bo.push_back(o.bo.back() + (a.bo[i + 1] - a.bo[i]));
    o.cv.insert(o.cv.end(), a.cv.begin() + std::ptrdiff_t(a.co[i]), a.cv.begin() + std::ptrdiff_t(a.co[i + 1]));
    o.co.push_back(std::uint32_t(o.cv.size()));
  }
  return o;
}

Out run_cpp(const Flat& c, bool single, double birth, double death) {
  Out o;
  try {
    const auto b = single ? tdageom::volume_optimal_cycle_merge_tree_flat(c.view(), c.ambient, birth, death)
                          : tdageom::volume_optimal_cycles_merge_tree_flat(c.view(), c.ambient);
    o.birth = b.birth;
    o.death = b.death;
    o.found = b.found;
    o.vo = b.volume_offsets;
    o.vv = b.volume_vertices;
    o.bo = b.boundary_offsets;
    o.bv = b.boundary_vertices;
    o.co = b.cycle_vertex_offsets;
    o.cv = b.cycle_vertices;
  } catch (const std::exception& e) {
    o.error = e.what();
  }
  return o;
}

bool bits_equal(const std::vector<double>& a, const std::vector<double>& b) {
  return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
}

bool identical(const Out& a, const Out& b) {
  return a.error == b.error && bits_equal(a.birth, b.birth) && bits_equal(a.death, b.death) && a.found == b.found &&
         a.vo == b.vo && a.vv == b.vv && a.bo == b.bo && a.bv == b.bv && a.co == b.co && a.cv == b.cv;
}

// Result r as one comparable record.
struct Rec {
  double birth, death;
  std::uint8_t found;
  std::vector<std::int32_t> vv, bv, cv;
  bool operator==(const Rec& o) const {
    return std::memcmp(&birth, &o.birth, 8) == 0 && std::memcmp(&death, &o.death, 8) == 0 && found == o.found &&
           vv == o.vv && bv == o.bv && cv == o.cv;
  }
};

std::vector<Rec> records(const Out& o, int ambient) {
  std::vector<Rec> r;
  const std::size_t vw = std::size_t(ambient) + 1, bw = std::size_t(ambient);
  for (std::size_t i = 0; i < o.birth.size(); ++i) {
    Rec x{o.birth[i], o.death[i], o.found[i], {}, {}, {}};
    x.vv.assign(o.vv.begin() + std::ptrdiff_t(o.vo[i] * vw), o.vv.begin() + std::ptrdiff_t(o.vo[i + 1] * vw));
    x.bv.assign(o.bv.begin() + std::ptrdiff_t(o.bo[i] * bw), o.bv.begin() + std::ptrdiff_t(o.bo[i + 1] * bw));
    x.cv.assign(o.cv.begin() + std::ptrdiff_t(o.co[i]), o.cv.begin() + std::ptrdiff_t(o.co[i + 1]));
    r.push_back(std::move(x));
  }
  return r;
}

// Same records, and every position whose record differs lies in a run of
// equal (birth, death) that holds the same records as a multiset.
bool only_tie_order(const Out& a, const Out& b, int ambient) {
  if (a.error != b.error || a.birth.size() != b.birth.size()) return false;
  const auto ra = records(a, ambient), rb = records(b, ambient);
  std::size_t i = 0;
  while (i < ra.size()) {
    std::size_t j = i;
    while (j < ra.size() && ra[j].birth == ra[i].birth && ra[j].death == ra[i].death) ++j;
    for (std::size_t k = i; k < j; ++k) {
      if (!(rb[k].birth == ra[i].birth && rb[k].death == ra[i].death)) return false;
      if (std::count(ra.begin() + std::ptrdiff_t(i), ra.begin() + std::ptrdiff_t(j), rb[k]) !=
          std::count(rb.begin() + std::ptrdiff_t(i), rb.begin() + std::ptrdiff_t(j), rb[k]))
        return false;
    }
    i = j;
  }
  return true;
}

// Largest run of equal (birth, death) among the results.
std::size_t largest_tie(const Out& o) {
  std::size_t best = o.birth.empty() ? 0 : 1, run = 1;
  for (std::size_t i = 1; i < o.birth.size(); ++i) {
    run = (o.birth[i] == o.birth[i - 1] && o.death[i] == o.death[i - 1]) ? run + 1 : 1;
    best = std::max(best, run);
  }
  return best;
}

Flat alpha(std::mt19937_64& rng, int n, bool planar, bool weighted, const std::string& name) {
  std::uniform_real_distribution<double> u(0, 1);
  std::vector<double> coords;
  for (int i = 0; i < n; ++i) {
    const double x = u(rng), y = u(rng), z = planar ? 0.0 : u(rng);
    const double w = weighted ? 0.01 * u(rng) : 0.0;
    coords.insert(coords.end(), {x, y, z, w});
  }
  Flat c;
  c.name = name;
  c.ambient = planar ? 2 : 3;
  for (const auto& s : tdageom::weighted_alpha_complex_3d(coords)) c.add(s.vertices, s.filtration);
  return c;
}

Flat shuffled(const Flat& c, std::mt19937_64& rng, bool reverse_vertices) {
  std::vector<std::size_t> idx(c.values.size());
  for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = i;
  std::shuffle(idx.begin(), idx.end(), rng);
  Flat out;
  out.name = c.name + "_shuffled";
  out.ambient = c.ambient;
  for (const auto i : idx) {
    std::vector<int> v(c.vertices.begin() + c.offsets[i], c.vertices.begin() + c.offsets[i + 1]);
    if (reverse_vertices) std::reverse(v.begin(), v.end());
    out.add(v, c.values[i]);
  }
  return out;
}

// Values rounded up to a 1/8 grid of the value range: monotone, many ties.
Flat quantized(const Flat& c) {
  Flat out = c;
  out.name = c.name + "_q8";
  double hi = 0;
  for (double v : c.values) hi = std::max(hi, v);
  if (!(hi > 0)) return out;
  for (double& v : out.values) v = std::ceil(v / hi * 8.0) / 8.0;
  return out;
}

// k x k squares split on a diagonal, values on a 1/8 grid
// (test_volume_optimal_fast.cpp's grid_triangulation).
Flat grid_triangulation(int k, std::uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::uniform_int_distribution<int> step(0, 7);
  auto id = [&](int x, int y) { return y * (k + 1) + x; };
  std::map<std::vector<int>, double> value;
  for (int v = 0; v < (k + 1) * (k + 1); ++v) value[{v}] = 0;
  std::vector<std::vector<int>> tris;
  for (int y = 0; y < k; ++y)
    for (int x = 0; x < k; ++x) {
      tris.push_back({id(x, y), id(x + 1, y), id(x + 1, y + 1)});
      tris.push_back({id(x, y), id(x, y + 1), id(x + 1, y + 1)});
    }
  for (auto& t : tris) {
    std::sort(t.begin(), t.end());
    for (int i = 0; i < 3; ++i)
      for (int j = i + 1; j < 3; ++j) {
        std::vector<int> e = {t[i], t[j]};
        if (!value.count(e)) value[e] = 1 + step(rng) / 8.0;
      }
  }
  for (const auto& t : tris) {
    double m = std::max({value[{t[0], t[1]}], value[{t[0], t[2]}], value[{t[1], t[2]}]});
    value[t] = std::max(m, 2 + step(rng) / 8.0);
  }
  Flat c;
  c.name = "grid_" + std::to_string(k) + "_" + std::to_string(seed);
  c.ambient = 2;
  for (const auto& [v, f] : value) c.add(v, f);
  return c;
}

struct Tally {
  long cases = 0, identical_all = 0, tie_order_only = 0, mismatch = 0;
  long single_queries = 0, single_identical = 0, single_mismatch = 0;
  long min_persistence = 0, min_persistence_identical = 0;
  long reference_checked = 0, reference_identical = 0;
  long results = 0, cases_with_ties = 0, errors_cases = 0;
  std::size_t max_tie = 0, max_pairs = 0;
  bool failed() const {
    return tie_order_only || mismatch || single_mismatch || min_persistence != min_persistence_identical ||
           reference_checked != reference_identical;
  }
};

void check_one(const Flat& c, Tally& t, bool with_reference) {
  ++t.cases;
  const Out want = run_cpp(c, false, 0, 0);
  const Out got = run_rust(c, false, 0, 0);
  if (!want.error.empty()) ++t.errors_cases;
  t.results += long(want.birth.size());
  t.max_pairs = std::max(t.max_pairs, want.birth.size());
  const std::size_t tie = largest_tie(want);
  if (tie > 1) ++t.cases_with_ties;
  t.max_tie = std::max(t.max_tie, tie);
  if (identical(want, got)) {
    ++t.identical_all;
  } else if (only_tie_order(want, got, c.ambient)) {
    ++t.tie_order_only;
    std::printf("  TIE ORDER: %s (%zu results, largest tie %zu)\n", c.name.c_str(), want.birth.size(), tie);
  } else {
    ++t.mismatch;
    std::printf("  MISMATCH: %s (C++ error '%s', Rust error '%s', %zu vs %zu results)\n", c.name.c_str(),
                want.error.c_str(), got.error.c_str(), want.birth.size(), got.birth.size());
  }
  if (with_reference) {
    ++t.reference_checked;
    if (identical(run_reference(c, false, 0, 0), got)) {
      ++t.reference_identical;
    } else {
      std::printf("  REFERENCE MISMATCH: %s\n", c.name.c_str());
    }
  }
  if (!want.error.empty()) return;
  if (!want.birth.empty()) {
    std::vector<double> pers;
    for (std::size_t i = 0; i < want.birth.size(); ++i) pers.push_back(want.death[i] - want.birth[i]);
    std::sort(pers.begin(), pers.end());
    const double median = pers[pers.size() / 2];
    ++t.min_persistence;
    if (identical(filtered(want, c.ambient, median), run_rust(c, false, 0, 0, median))) {
      ++t.min_persistence_identical;
    } else {
      std::printf("  MIN-PERSISTENCE MISMATCH: %s at %.17g\n", c.name.c_str(), median);
    }
  }
  std::vector<std::pair<double, double>> queries = {{1e9, 2e9}};
  for (std::size_t k = 0; k < 4 && !want.birth.empty(); ++k) {
    const std::size_t r = k * (want.birth.size() - 1) / 3;
    const double b = want.birth[r], d = want.death[r];
    queries.push_back({b, d});
    queries.push_back({b + 5e-10, d - 5e-10});
    queries.push_back({b + 2e-9, d});
  }
  for (const auto& q : queries) {
    ++t.single_queries;
    const Out w1 = run_cpp(c, true, q.first, q.second);
    const Out g1 = run_rust(c, true, q.first, q.second);
    bool same = identical(w1, g1);
    if (same && with_reference) same = identical(run_reference(c, true, q.first, q.second), g1);
    if (same) {
      ++t.single_identical;
    } else {
      ++t.single_mismatch;
      std::printf("  SINGLE-PAIR MISMATCH: %s (%.17g, %.17g)\n", c.name.c_str(), q.first, q.second);
    }
  }
}

void print(const char* what, const Tally& t) {
  std::printf(
      "%s: %ld complexes, %ld results; all pairs identical %ld, tie order only %ld, mismatch %ld; "
      "minPersistence identical %ld / %ld; single-pair queries identical %ld / %ld; frozen reference identical "
      "%ld / %ld; complexes with (birth, death) ties %ld (largest run %zu); most pairs in one complex %zu; "
      "refused %ld\n",
      what, t.cases, t.results, t.identical_all, t.tie_order_only, t.mismatch, t.min_persistence_identical,
      t.min_persistence, t.single_identical, t.single_queries, t.reference_identical, t.reference_checked,
      t.cases_with_ties, t.max_tie, t.max_pairs, t.errors_cases);
}

int check(long cases) {
  std::mt19937_64 rng(20261015);
  std::uniform_int_distribution<int> size(4, 300);
  Tally random_alpha;
  for (long i = 0; i < cases; ++i) {
    const bool planar = (i % 2) == 1;
    const bool weighted = (i % 5) == 4;
    const int n = size(rng);
    Flat c = alpha(rng, n, planar, weighted, "alpha_" + std::to_string(i));
    if ((i % 4) >= 2) c = shuffled(c, rng, (i % 4) == 3);
    check_one(c, random_alpha, i % 10 == 0);
  }
  print("random alpha", random_alpha);

  Tally ties;
  for (long i = 0; i < 1000; ++i) {
    const int n = 20 + int(i % 200);
    check_one(quantized(alpha(rng, n, (i % 2) == 1, false, "alpha_tie_" + std::to_string(i))), ties, i % 10 == 0);
  }
  for (int k = 2; k <= 40; ++k)
    for (std::uint64_t s = 0; s < 5; ++s) {
      const Flat g = grid_triangulation(k, 1000 * std::uint64_t(k) + s);
      check_one(g, ties, true);
      if (s == 0) check_one(shuffled(g, rng, true), ties, true);
    }
  print("tie-heavy", ties);

  // Refusals (test_volume_optimal_fast.cpp's list, flat).
  Tally refusals;
  const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
  const std::vector<std::pair<std::vector<std::vector<int>>, std::pair<std::vector<double>, int>>> bad = {
      {{{0, 1, 2}}, {{1}, 2}},
      {{{0}, {1}, {0, 1}}, {{2, 0, 1}, 1}},
      {{{0}, {1}, {0, 1}, {0, 0}}, {{0, 0, 1, 1}, 2}},
      {{{0}, {1}, {2}, {0, 1}, {0, 2}, {1, 2}, {0, 1, 2}}, {{0, 0, 0, 1, 1, 1, 2}, 1}},
      {{{0}, {1}, {0, 1}, {}}, {{0, 0, 1, 1}, 2}},
      {{{0}, {1}, {0, 1}}, {{0, nan, 1}, 2}},
      {{{0}, {1}, {0, 1}}, {{0, 0, inf}, 2}},
      {{{0}, {1}, {2}, {3}, {4}, {0, 1}, {0, 2}, {1, 2}, {0, 3}, {1, 3}, {0, 4}, {1, 4}, {0, 1, 2}, {0, 1, 3}, {0, 1, 4}},
       {{0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2}, 2}},
      {{{0}}, {{0}, 0}},
      {{{}, {0}}, {{nan, 0}, 1}},
      {{{0}, {1, 1}}, {{nan, 0}, 1}},
      {{{0, 1, 2}, {0, 1}}, {{1, 1}, 1}},
      {{{0}, {1}, {2}, {3}, {4}, {0, 1}, {0, 2}, {1, 2}, {0, 3}, {1, 3}, {0, 4}, {0, 1, 2}, {0, 1, 3}, {0, 1, 4}},
       {{0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 2, 2, 2}, 2}},
  };
  for (const auto& b : bad) {
    Flat c;
    c.name = "refusal";
    c.ambient = b.second.second;
    for (std::size_t i = 0; i < b.first.size(); ++i) c.add(b.first[i], b.second.first[i]);
    if (run_cpp(c, false, 0, 0).error.empty()) {
      std::printf("  NOT REFUSED: refusal %zu\n", std::size_t(&b - bad.data()));
      ++refusals.mismatch;
    }
    check_one(c, refusals, true);
  }
  {
    Flat tri;
    tri.name = "single_pair_refusal";
    tri.ambient = 2;
    const std::vector<std::vector<int>> s = {{0}, {1}, {2}, {0, 1}, {1, 2}, {0, 2}, {0, 1, 2}};
    const std::vector<double> f = {0, 0, 0, 1, 1, 2, 3};
    for (std::size_t i = 0; i < s.size(); ++i) tri.add(s[i], f[i]);
    for (const auto& q : std::vector<std::pair<double, double>>{{2, inf}, {nan, 3}, {3, 2}}) {
      ++refusals.single_queries;
      const Out w = run_cpp(tri, true, q.first, q.second), g = run_rust(tri, true, q.first, q.second);
      if (identical(w, g) && !w.error.empty()) ++refusals.single_identical; else ++refusals.single_mismatch;
    }
  }
  print("refusals", refusals);
  return (random_alpha.failed() || ties.failed() || refusals.failed()) ? 1 : 0;
}

double now_ms() {
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

void free_rust(TdaResult r) { tda_result_free(&r); }

int time_mode(int rounds) {
  struct Case {
    const char* name;
    int n;
    bool planar;
  };
  const Case cases[] = {{"alpha_3d_1k", 1000, false},   {"alpha_3d_10k", 10000, false}, {"alpha_3d_50k", 50000, false},
                        {"alpha_2d_10k", 10000, true},  {"alpha_2d_100k", 100000, true}};
  std::mt19937_64 rng(77);
  for (const auto& k : cases) {
    const Flat c = alpha(rng, k.n, k.planar, false, k.name);
    // agreement on the timed input first
    const Out w = run_cpp(c, false, 0, 0), g = run_rust(c, false, 0, 0);
    const bool same = identical(w, g);
    // the longest pair, for the single-pair timing
    std::size_t best = 0;
    for (std::size_t i = 0; i < w.birth.size(); ++i)
      if (w.death[i] - w.birth[i] > w.death[best] - w.birth[best]) best = i;
    const double qb = w.birth.empty() ? 0 : w.birth[best], qd = w.birth.empty() ? 0 : w.death[best];
    const auto rust = [&](bool single) {
      free_rust(tda_volume_optimal_cycles(c.vertices.data(), c.vertices.size(), c.offsets.data(), c.offsets.size(),
                                          c.values.data(), c.values.size(), c.ambient, single ? 1 : 0, qb, qd, 0));
    };
    std::vector<double> ca, ra, cs, rs;
    for (int r = 0; r < rounds; ++r) {
      // alternate which side goes first
      for (int side = 0; side < 2; ++side) {
        const bool is_rust = ((r + side) % 2) == 1;
        double t0 = now_ms();
        if (is_rust) {
          rust(false);
          ra.push_back(now_ms() - t0);
        } else {
          auto b = tdageom::volume_optimal_cycles_merge_tree_flat(c.view(), c.ambient);
          ca.push_back(now_ms() - t0);
        }
        t0 = now_ms();
        if (is_rust) {
          rust(true);
          rs.push_back(now_ms() - t0);
        } else {
          auto b = tdageom::volume_optimal_cycle_merge_tree_flat(c.view(), c.ambient, qb, qd);
          cs.push_back(now_ms() - t0);
        }
      }
    }
    auto med = [](std::vector<double> v) {
      std::sort(v.begin(), v.end());
      return v[v.size() / 2];
    };
    std::printf(
        "%-14s simplices %8zu pairs %6zu identical %s | all pairs: C++ %8.3f ms, Rust %8.3f ms, Rust/C++ %.3f | "
        "one pair: C++ %8.3f ms, Rust %8.3f ms, Rust/C++ %.3f\n",
        k.name, c.values.size(), w.birth.size(), same ? "yes" : "NO", med(ca), med(ra), med(ra) / med(ca), med(cs),
        med(rs), med(rs) / med(cs));
  }
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "check";
  if (mode == "check") return check(argc > 2 ? std::atol(argv[2]) : 10000);
  if (mode == "time") return time_mode(argc > 2 ? std::atoi(argv[2]) : 11);
  std::fprintf(stderr, "usage: differential check [cases] | differential time [rounds]\n");
  return 2;
}
