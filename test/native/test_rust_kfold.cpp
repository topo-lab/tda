// Native differential: the Rust k-fold cover builder (rust/tda-core/src/kfold,
// through the probe tda_kfold_probe of rust/tda-core-c/src/kfold.rs) against
// the C++ builder it replaced (kfold_cover.hpp, kept as the oracle), on the
// same inputs, compiled without contraction (-ffp-contract=off, as the WASM
// has no FMA).
//
// "Equal" means: the same refusal class and text, or the same mosaic labels,
// the same simplices in the same order with the same vertex ids and the same
// value bits (-0 included), and the same diagnostics (hidden level sites and
// duplicate simplices included).
//
// TDA_DIFF_SCALE (default 1, the size run.sh uses under the sanitizers)
// multiplies every corpus; the full differential of the port ran at 40.
#include "tdd.hpp"

#include "kfold_cover.hpp"

#include <algorithm>
#include <cinttypes>
#include <cstdint>
#include <cstdlib>
#include <cstring>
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
TdaResult tda_kfold_probe(const double* coords, std::size_t len, std::int32_t k, double max_squared_radius,
                          std::int32_t max_simplex_dim, std::uint32_t brute_force, std::size_t exact_fallback_cap);
}

namespace {

int scale() {
  const char* s = std::getenv("TDA_DIFF_SCALE");
  const int v = s ? std::atoi(s) : 1;
  return v > 0 ? v : 1;
}

struct Rng {
  std::uint64_t s;
  explicit Rng(std::uint64_t seed) : s(seed * 0x9e3779b97f4a7c15ull + 0x2545f4914f6cdd1dull) {}
  std::uint64_t bits() {
    s ^= s >> 12;
    s ^= s << 25;
    s ^= s >> 27;
    return s * 0x2545f4914f6cdd1dull;
  }
  double uniform() { return double(bits() >> 11) / 9007199254740992.0; }
  int below(int n) { return int(bits() % std::uint64_t(n)); }
};

std::uint64_t bits_of(double x) {
  std::uint64_t u;
  std::memcpy(&u, &x, sizeof u);
  return u;
}

// One build's outcome, either form.
struct Outcome {
  bool failed = false;
  int status = 0;  // 1 invalid_argument, 2 length_error, 3 other
  std::string message;
  std::vector<double> packed;  // the probe's layout
};

Outcome rust_build(const std::vector<double>& coords, int k, double cutoff, int cap, bool brute, std::size_t fb_cap) {
  TdaResult r = tda_kfold_probe(coords.data(), coords.size(), k, cutoff, cap, brute ? 1 : 0, fb_cap);
  Outcome o;
  if (r.status != 0) {
    o.failed = true;
    o.status = int(r.status);
    o.message.assign(r.error, r.error_len);
  } else {
    o.packed.assign(r.data, r.data + r.len);
  }
  tda_result_free(&r);
  return o;
}

std::vector<double> pack(const tdageom::KFoldCoverComplex& c, int k) {
  std::vector<double> out;
  const auto& d = c.diagnostics;
  out.push_back(double(c.mosaic_vertices.size()));
  out.push_back(double(k));
  for (const auto& v : c.mosaic_vertices) {
    for (const int a : v) out.push_back(double(a));
  }
  out.push_back(double(c.simplices.size()));
  std::size_t off = 0;
  out.push_back(0);
  for (const auto& s : c.simplices) {
    off += s.vertices.size();
    out.push_back(double(off));
  }
  for (const auto& s : c.simplices) {
    for (const int v : s.vertices) out.push_back(double(v));
  }
  for (const auto& s : c.simplices) out.push_back(s.filtration);
  out.push_back(double(d.num_mosaic_vertices));
  out.push_back(double(d.num_mosaic_cells));
  for (const std::size_t x : d.mosaic_cells_by_dim) out.push_back(double(x));
  out.push_back(double(d.num_octahedra));
  out.push_back(double(d.num_top_rhomboids));
  out.push_back(double(d.clamped_cells));
  out.push_back(double(d.exact_sign_fallbacks));
  out.push_back(double(d.interval_anomalies));
  out.push_back(double(d.hidden_level_vertices));
  out.push_back(d.used_exact_fallback ? 1.0 : 0.0);
  out.push_back(double(d.duplicate_simplices));
  out.push_back(d.squared_radius_bound);
  out.push_back(double(d.num_points));
  return out;
}

Outcome cpp_build(const std::vector<double>& coords, int k, double cutoff, int cap, bool brute, int fb_cap) {
  Outcome o;
  const int saved = tdageom::detail_kfold::exact_fallback_max_points();
  tdageom::detail_kfold::exact_fallback_max_points() = fb_cap;
  try {
    const auto c = brute ? tdageom::kfold_cover_complex_3d_brute_force(coords, k, cutoff, cap)
                         : tdageom::kfold_cover_complex_3d(coords, k, cutoff, cap);
    o.packed = pack(c, k);
  } catch (const std::invalid_argument& e) {
    o.failed = true;
    o.status = 1;
    o.message = e.what();
  } catch (const std::length_error& e) {
    o.failed = true;
    o.status = 2;
    o.message = e.what();
  } catch (const std::exception& e) {
    o.failed = true;
    o.status = 3;
    o.message = e.what();
  }
  tdageom::detail_kfold::exact_fallback_max_points() = saved;
  return o;
}

struct Tally {
  std::size_t builds = 0, refusals = 0, simplices = 0, fallbacks = 0, exact_signs = 0, differing = 0;
  void print(const char* what) const {
    std::printf("  %-34s %7zu builds, %7zu refusals, %10zu simplices, %5zu exact fallbacks, %7zu exact side signs: %zu differing\n",
                what, builds, refusals, simplices, fallbacks, exact_signs, differing);
  }
};

// Index of the diagnostics block in a packed result.
std::size_t diag_at(const std::vector<double>& p) {
  const std::size_t mosaic = std::size_t(p[0]) * std::size_t(p[1]);
  const std::size_t simplices = std::size_t(p[2 + mosaic]);
  const std::size_t vertices = std::size_t(p[3 + mosaic + simplices]);
  return 2 + mosaic + 1 + (simplices + 1) + vertices + simplices;
}

void compare(Tally& t, const char* what, const std::vector<double>& coords, int k, double cutoff = INFINITY,
             int cap = 3, bool brute = false, int fb_cap = 128) {
  const Outcome a = rust_build(coords, k, cutoff, cap, brute, std::size_t(fb_cap));
  const Outcome b = cpp_build(coords, k, cutoff, cap, brute, fb_cap);
  ++t.builds;
  bool same = a.failed == b.failed;
  if (same && a.failed) {
    same = a.status == b.status && a.message == b.message;
    ++t.refusals;
  } else if (same) {
    same = a.packed.size() == b.packed.size();
    for (std::size_t i = 0; same && i < a.packed.size(); ++i) same = bits_of(a.packed[i]) == bits_of(b.packed[i]);
    if (same) {
      const std::size_t mosaic = std::size_t(a.packed[0]) * std::size_t(a.packed[1]);
      t.simplices += std::size_t(a.packed[2 + mosaic]);
      const std::size_t d = diag_at(a.packed);
      t.exact_signs += std::size_t(a.packed[d + 9]);
      t.fallbacks += a.packed[d + 12] != 0 ? 1 : 0;
    }
  }
  if (!same) {
    ++t.differing;
    if (t.differing <= 5) {
      std::printf("  DIFF %s (n=%zu k=%d cutoff=%g cap=%d brute=%d): rust %s / c++ %s\n", what, coords.size() / 3, k,
                  cutoff, cap, int(brute), a.failed ? a.message.c_str() : "result",
                  b.failed ? b.message.c_str() : "result");
    }
  }
}

std::vector<double> uniform(Rng& r, int n, double s = 1.0, double off = 0.0) {
  std::vector<double> p(std::size_t(3 * n));
  for (auto& x : p) x = off + s * r.uniform();
  return p;
}

std::vector<double> grid(int side, double step = 1.0) {
  std::vector<double> p;
  for (int x = 0; x < side; ++x)
    for (int y = 0; y < side; ++y)
      for (int z = 0; z < side; ++z) {
        p.push_back(step * x);
        p.push_back(step * y);
        p.push_back(step * z);
      }
  return p;
}

std::vector<double> jittered(std::vector<double> p, Rng& r, double amp) {
  for (auto& x : p) x += (r.uniform() - 0.5) * amp;
  return p;
}

std::vector<double> fcc(int side) {
  std::vector<double> p;
  for (int x = 0; x < side; ++x)
    for (int y = 0; y < side; ++y)
      for (int z = 0; z < side; ++z)
        if ((x + y + z) % 2 == 0) {
          p.push_back(x);
          p.push_back(y);
          p.push_back(z);
        }
  return p;
}

// m points on the unit sphere up to rounding (inverse stereographic
// projection of scattered rationals).
std::vector<double> sphere(int m, int a, int b) {
  std::vector<double> p;
  for (int i = 0; i < m; ++i) {
    const double u = double((i * a) % 101) / 25 - 2, v = double((i * b) % 103) / 26 - 2;
    const double s = u * u + v * v + 1;
    p.push_back(2 * u / s);
    p.push_back(2 * v / s);
    p.push_back((u * u + v * v - 1) / s);
  }
  return p;
}

std::vector<double> lattice_subset(Rng& r, int side, int n) {
  std::vector<int> cells(std::size_t(side * side * side));
  for (std::size_t i = 0; i < cells.size(); ++i) cells[i] = int(i);
  for (std::size_t i = cells.size() - 1; i > 0; --i) std::swap(cells[i], cells[std::size_t(r.below(int(i) + 1))]);
  std::vector<double> p;
  for (int i = 0; i < n; ++i) {
    const int c = cells[std::size_t(i)];
    p.push_back(c % side);
    p.push_back((c / side) % side);
    p.push_back(c / side / side);
  }
  return p;
}

}  // namespace

TEST(rust_kfold_equals_the_cpp_builder_in_general_position) {
  Tally t;
  Rng r(1);
  const int s = scale();
  for (int rep = 0; rep < 3 * s; ++rep) {
    const int n = 5 + r.below(56);
    const auto p = uniform(r, n);
    for (int k = 1; k <= 6 && k <= n - 3; ++k) compare(t, "uniform", p, k);
  }
  for (int rep = 0; rep < s; ++rep) {
    // Clustered (sum of uniforms), anisotropic, offset and scaled clouds.
    const int n = 10 + r.below(40);
    std::vector<double> g(std::size_t(3 * n));
    for (auto& x : g) x = r.uniform() + r.uniform() + r.uniform() - 1.5;
    std::vector<double> an = uniform(r, n);
    for (std::size_t i = 0; i < an.size(); ++i) an[i] *= (i % 3 == 0 ? 1e-3 : i % 3 == 1 ? 1.0 : 1e3);
    const double scales[] = {1e-150, 1e-40, 1e-8, 1e8, 1e40, 1e150, 1e153};
    const double offsets[] = {1e3, 1e6, 1e9, 1e12};
    const auto u = uniform(r, n);
    for (int k = 1; k <= 4; ++k) {
      compare(t, "clustered", g, k);
      compare(t, "anisotropic", an, k);
      std::vector<double> sc = u;
      const double f = scales[r.below(7)];
      for (auto& x : sc) x *= f;
      compare(t, "scaled", sc, k);
      std::vector<double> of = u;
      const double o = offsets[r.below(4)];
      for (auto& x : of) x += o;
      compare(t, "offset", of, k);
    }
  }
  // Large k: records of k + 4 indices too wide for the builder's 128-bit
  // packed sort keys, so its record-comparison path runs.
  for (int rep = 0; rep < s; ++rep) {
    const int n = 26 + r.below(14);
    const auto p = uniform(r, n);
    for (const int k : {12, 17, n - 4}) compare(t, "large k", p, k);
  }
  t.print("general position");
  CHECK(t.differing == 0);
}

TEST(rust_kfold_equals_the_cpp_builder_with_cutoffs_and_caps) {
  Tally t;
  Rng r(2);
  for (int rep = 0; rep < 2 * scale(); ++rep) {
    const int n = 12 + r.below(30);
    const auto p = uniform(r, n);
    for (int k = 1; k <= 4; ++k) {
      for (const double cut : {1e-300, 0.001, 0.01, 0.05, 0.2, 1.0}) compare(t, "cutoff", p, k, cut);
      for (int cap = -1; cap <= 4; ++cap) compare(t, "cap", p, k, INFINITY, cap);
      compare(t, "cutoff and cap", p, k, 0.03, 1 + r.below(2));
    }
  }
  t.print("cutoffs and caps");
  CHECK(t.differing == 0);
}

TEST(rust_kfold_equals_the_cpp_builder_on_lattices_and_near_spheres) {
  Tally t;
  Rng r(3);
  const int s = scale();
  // 30 sites of the 5^3 lattice with exactly zero side signs of both kinds:
  // reading a zero as exclusion changes this mosaic (kfold/tests.rs
  // side_test_ties, mutants M18 and M19 of report 13).
  const std::vector<double> tie_lattice = {
      0, 0, 0, 2, 4, 1, 2, 2, 4, 3, 0, 3, 3, 0, 4, 4, 0, 3, 2, 0, 3, 3, 0, 0, 2, 0, 0, 3, 3, 2,
      2, 1, 0, 3, 4, 0, 0, 1, 0, 4, 3, 1, 2, 1, 3, 3, 0, 2, 4, 2, 1, 3, 3, 0, 0, 0, 3, 1, 1, 3,
      3, 3, 3, 3, 3, 1, 4, 3, 3, 0, 0, 2, 3, 0, 1, 0, 3, 1, 0, 3, 3, 0, 2, 4, 1, 2, 0, 0, 2, 3};
  compare(t, "tie lattice", tie_lattice, 1);
  // An exact zero beyond depth k in the exact fallback (kfold/tests.rs
  // the_exact_fallback_stops_at_depth_k; mutant M9 of report 13).
  const std::vector<double> zero_beyond_depth = {
      0, -1, -2, -4, 4, -5, -6, 1, 3, 4, 6, -3, -4, 4, 4, -3, 2, 0, -2, -3, 5, 5, 3, 4,
      4, -5, 4, 6, -1, 1, -5, 3, 5, -3, -6, 6, 1, 8, -4, 3, 6, 6, -6, -3, 6, 4, 4, -7};
  for (int k = 3; k <= 7; ++k) compare(t, "zero beyond depth k", zero_beyond_depth, k);
  for (int k = 1; k <= 4; ++k) {
    compare(t, "grid 3^3", grid(3), k);
    compare(t, "grid 2^3", grid(2), k);
    compare(t, "fcc 4", fcc(4), k);
  }
  for (int rep = 0; rep < s; ++rep) {
    for (const double amp : {1e-2, 1e-4, 1e-6, 1e-9, 1e-12, 1e-14}) {
      const auto g = jittered(grid(3), r, amp);
      const auto f = jittered(fcc(4), r, amp);
      for (int k = 1; k <= 3; ++k) {
        compare(t, "jittered grid", g, k);
        compare(t, "jittered fcc", f, k);
      }
    }
    for (int k = 1; k <= 3; ++k) {
      compare(t, "lattice subset 5^3", lattice_subset(r, 5, 12 + r.below(30)), k);
      compare(t, "lattice subset 9^3", lattice_subset(r, 9, 12 + r.below(40)), k);
    }
  }
  // Near-spherical clouds: the exact fallback, its exact zeros, its cap.
  for (int rep = 0; rep < s; ++rep) {
    const int m = 8 + r.below(23);
    const auto sp = sphere(m, 7 + 2 * r.below(40), 11 + 2 * r.below(40));
    for (int k = 1; k <= 4 && k <= m - 3; ++k) {
      compare(t, "sphere", sp, k);
      compare(t, "sphere, fallback cap 10", sp, k, INFINITY, 3, false, 10);
    }
  }
  t.print("lattices and near-spheres");
  CHECK(t.differing == 0);
  CHECK(t.fallbacks > 0);
  CHECK(t.exact_signs > 0);
}

TEST(rust_kfold_brute_force_equals_the_cpp_brute_force) {
  Tally t;
  Rng r(4);
  for (int rep = 0; rep < scale(); ++rep) {
    const int n = 6 + r.below(14);
    const auto p = uniform(r, n);
    const auto g = jittered(grid(2), r, 1e-9);
    for (int k = 1; k <= 4 && k <= n - 3; ++k) {
      compare(t, "brute force uniform", p, k, INFINITY, 3, true);
      compare(t, "brute force cube", g, k <= 5 ? k : 1, INFINITY, 3, true);
      compare(t, "brute force grid 2^3", grid(2), k, INFINITY, 3, true);
    }
  }
  t.print("brute force");
  CHECK(t.differing == 0);
}

TEST(rust_kfold_refuses_like_the_cpp_builder) {
  Tally t;
  Rng r(5);
  const auto p = uniform(r, 20);
  // k out of range, empty and ragged input.
  for (const int k : {-2147483647 - 1, -1, 0, 17, 18, 2147483647}) compare(t, "k", p, k);
  compare(t, "empty", {}, 1);
  compare(t, "ragged", std::vector<double>(p.begin(), p.end() - 1), 1);
  // Flat input of every rank, nearly flat slabs.
  std::vector<double> plane = p, line, same;
  for (std::size_t i = 2; i < plane.size(); i += 3) plane[i] = 0.25;
  for (int i = 0; i < 10; ++i) {
    line.insert(line.end(), {double(i), 2.0 * i, -3.0 * i});
    same.insert(same.end(), {1.0, 2.0, 3.0});
  }
  // Thicknesses around the rank tolerance (1e-22 of the squared extent).
  for (const double th : {1e-13, 1e-11, 1.5e-11, 2e-11, 3e-11, 5e-11, 1e-10, 1e-9}) {
    std::vector<double> slab = p;
    for (std::size_t i = 2; i < slab.size(); i += 3) slab[i] *= th;
    compare(t, "slab", slab, 1);
    compare(t, "slab", slab, 2);
  }
  compare(t, "plane", plane, 1);
  // Ties in the rank check decide the rank near the tolerance (kfold/tests.rs
  // rank_ties_go_to_the_first_point; mutant M3 of report 13).
  compare(t, "rank tie", {5, 0, 0, 0, 5, 0, -4, -3, 0, -5, 0, 0, 1, 2, 7e-11}, 1);
  compare(t, "rank tie", {5, 0, 0, -4, -3, 0, 3, -4, 0, -5, 0, 0, 1, 2, 6.2e-11}, 1);
  compare(t, "rank tie", {5, 0, 0, -3, 4, 0, 3, -4, 0, -5, 0, 0, 1, 2, 7.8230428862e-11}, 1);
  compare(t, "line", line, 1);
  compare(t, "same", same, 1);
  // Non-finite coordinates (below the TypeScript checks).
  for (const double bad : {double(NAN), double(INFINITY), -double(INFINITY), 1e300, -1e300}) {
    std::vector<double> q = p;
    q[std::size_t(r.below(int(q.size())))] = bad;
    compare(t, "non-finite or huge", q, 1);
    compare(t, "non-finite or huge", q, 2);
  }
  // Coincident points: one or several pairs (distinct positions), at small
  // and large n, inserted anywhere.
  for (int rep = 0; rep < 20 * scale(); ++rep) {
    const int n = 6 + r.below(rep % 2 == 0 ? 20 : 300);
    const auto base = uniform(r, n);
    auto q = base;
    const int copies = 1 + r.below(3);
    for (int c = 0; c < copies; ++c) {
      const int from = c * (n / 3) + r.below(n / 3);  // distinct positions
      const int at = r.below(int(q.size() / 3) + 1);
      const std::vector<double> row(base.begin() + 3 * from, base.begin() + 3 * from + 3);
      q.insert(q.begin() + 3 * at, row.begin(), row.end());
    }
    compare(t, "coincident pairs", q, 1 + r.below(2));
  }
  t.print("refusals");
  CHECK(t.differing == 0);
}

// Three or more copies of one position: the one documented difference. The
// Rust refusal names the two smallest indices of the lexicographically first
// repeated position; the C++ named two copies of that same position, which
// two depending on its unstable std::sort.
TEST(rust_kfold_names_the_two_smallest_copies_of_a_repeated_position) {
  Rng r(7);
  std::size_t same = 0, other_pair = 0;
  for (int rep = 0; rep < 50 * scale(); ++rep) {
    const int n = 6 + r.below(300);
    auto q = uniform(r, n);
    const int from = r.below(n);
    const std::vector<double> row(q.begin() + 3 * from, q.begin() + 3 * from + 3);
    const int copies = 2 + r.below(4);
    for (int c = 0; c < copies; ++c) {
      const int at = r.below(int(q.size() / 3) + 1);
      q.insert(q.begin() + 3 * at, row.begin(), row.end());
    }
    std::vector<int> group;
    for (int i = 0; i < int(q.size() / 3); ++i) {
      if (q[3 * std::size_t(i)] == row[0] && q[3 * std::size_t(i) + 1] == row[1] && q[3 * std::size_t(i) + 2] == row[2]) {
        group.push_back(i);
      }
    }
    const Outcome a = rust_build(q, 1, INFINITY, 3, false, 128);
    const Outcome b = cpp_build(q, 1, INFINITY, 3, false, 128);
    const std::string want = "points " + std::to_string(group[0]) + " and " + std::to_string(group[1]) + " are identical";
    CHECK(a.failed && a.status == 1 && a.message.find(want) != std::string::npos);
    // The C++ named two members of the same group, in increasing order.
    bool cpp_in_group = false;
    for (std::size_t x = 0; x < group.size(); ++x) {
      for (std::size_t y = x + 1; y < group.size(); ++y) {
        const std::string pair = "points " + std::to_string(group[x]) + " and " + std::to_string(group[y]) + " are identical";
        cpp_in_group = cpp_in_group || b.message.find(pair) != std::string::npos;
      }
    }
    CHECK(b.failed && cpp_in_group);
    (a.message == b.message ? same : other_pair) += 1;
  }
  std::printf("  three or more copies: %zu same message, %zu another pair of the same position\n", same, other_pair);
}

TEST(rust_kfold_equals_the_cpp_builder_on_larger_clouds) {
  Tally t;
  Rng r(6);
  const int s = scale();
  for (int rep = 0; rep < s; ++rep) {
    const int n = 100 + r.below(100 * std::min(s, 3));
    const auto p = uniform(r, n);
    for (int k = 1; k <= 3; ++k) compare(t, "uniform", p, k);
  }
  t.print("larger clouds");
  CHECK(t.differing == 0);
}
