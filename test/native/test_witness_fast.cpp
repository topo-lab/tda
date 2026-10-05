// Bit-identity of the witness builder (src/geom/witness_complex.hpp, kd-tree
// / partial-selection nearest landmarks, hash-map simplex store) against the
// builder it replaced, frozen in witness_reference.hpp. Since 2026-10-05 the
// farthest-point sampling breaks an exact tie by the smallest index (the
// reference broke it by GUDHI's slot order), so the builders are compared on
// the same landmarks, ours, which test_sampling.cpp checks against the
// definition; on clouds without exact ties the two samplers agree, landmark for
// landmark.
//
// The failure list these tests answer is written out at the top of
// test/witness_voc.test.mjs (W1-W14); the items checked here are named per
// test. The end-to-end oracle there pins the public API to a recording of the
// old engine; this file pins the C++ builder itself, on many more inputs.
#include "tdd.hpp"

#include "../../src/geom/witness_complex.hpp"
#include "witness_reference.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <random>
#include <string>
#include <vector>

namespace {

struct Case {
  std::string name;
  std::vector<double> points;
  int dim;
  int landmarks;
  double alpha2;
  int max_dim;
};

std::vector<double> cloud(int n, int dim, std::uint64_t seed, double scale = 1,
                          double offset = 0) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0, 1);
  std::vector<double> p;
  p.reserve(std::size_t(n) * std::size_t(dim));
  for (int i = 0; i < n * dim; ++i) p.push_back(offset + scale * u(rng));
  return p;
}

std::vector<double> grid(int k, int dim) {
  std::vector<double> p;
  int total = 1;
  for (int d = 0; d < dim; ++d) total *= k;
  for (int i = 0; i < total; ++i) {
    int r = i;
    for (int d = 0; d < dim; ++d) {
      p.push_back(double(r % k));
      r /= k;
    }
  }
  return p;
}

std::vector<double> doubled(const std::vector<double>& p, int dim) {
  std::vector<double> out;
  for (std::size_t i = 0; i < p.size(); i += std::size_t(dim)) {
    for (int c = 0; c < 2; ++c) out.insert(out.end(), p.begin() + long(i), p.begin() + long(i) + dim);
  }
  return out;
}

std::uint64_t bits(double x) {
  std::uint64_t b;
  std::memcpy(&b, &x, sizeof b);
  return b;
}

// Canonical form: vertices ascending, simplices by (size, vertices).
std::vector<tdageom::WitnessSimplex> canonical(std::vector<tdageom::WitnessSimplex> s) {
  for (auto& x : s) std::sort(x.vertices.begin(), x.vertices.end());
  std::sort(s.begin(), s.end(), [](const auto& a, const auto& b) {
    if (a.vertices.size() != b.vertices.size()) return a.vertices.size() < b.vertices.size();
    return a.vertices < b.vertices;
  });
  return s;
}

std::vector<tdageom::WitnessSimplex> canonical(
    const std::vector<witness_reference::WitnessSimplex>& ref) {
  std::vector<tdageom::WitnessSimplex> s;
  for (const auto& x : ref) s.push_back({x.vertices, x.filtration});
  return canonical(std::move(s));
}

// Same set of simplices, every value bit equal, the reference enumeration
// run on our landmarks. Prints the first difference.
bool same_complex(const Case& c) {
  const auto landmarks = tdageom::choose_n_farthest_points(c.points, c.dim, std::size_t(c.landmarks), 0);
  const auto want = canonical(witness_reference::weak_witness_complex_from_table(
      witness_reference::nearest_landmark_table(c.points, c.dim, landmarks), c.alpha2, c.max_dim));
  const auto got = canonical(tdageom::euclidean_weak_witness_complex(
      c.points, c.dim, c.landmarks, c.alpha2, c.max_dim));
  if (got.size() != want.size()) {
    std::printf("  [%s] %zu simplices, reference %zu\n", c.name.c_str(), got.size(), want.size());
    return false;
  }
  for (std::size_t i = 0; i < got.size(); ++i) {
    if (got[i].vertices != want[i].vertices || bits(got[i].filtration) != bits(want[i].filtration)) {
      std::printf("  [%s] simplex %zu differs (value %.17g vs %.17g)\n", c.name.c_str(), i,
                  got[i].filtration, want[i].filtration);
      return false;
    }
  }
  return true;
}

}  // namespace

// W8: farthest-point sampling, landmark for landmark, on clouds without exact
// ties (the definition, ties included, is test_sampling.cpp's).
TEST(fps_matches_reference_landmark_for_landmark_without_ties) {
  std::vector<std::pair<std::vector<double>, int>> clouds = {
      {cloud(300, 3, 1), 3},  {cloud(500, 2, 2), 2},     {cloud(80, 1, 3), 1},
      {cloud(120, 4, 4), 4},  {cloud(60, 7, 5), 7},
      {cloud(200, 3, 7, 1, 1e6), 3},
  };
  for (const auto& [pts, dim] : clouds) {
    const std::size_t n = pts.size() / std::size_t(dim);
    for (const std::size_t k : {std::size_t(1), std::size_t(2), std::size_t(7), n / 3 + 1, n, n + 5}) {
      for (const std::size_t start : {std::size_t(0), n / 2, n - 1}) {
        const auto want = witness_reference::choose_n_farthest_points(pts, dim, k, start);
        const auto got = tdageom::choose_n_farthest_points(pts, dim, k, start);
        CHECK(got == want);
      }
    }
  }
  // With exact ties (a grid, repeated points) the two rules may part.
  int parted = 0;
  for (const auto& [pts, dim] : std::vector<std::pair<std::vector<double>, int>>{
           {grid(7, 2), 2}, {grid(4, 3), 3}, {doubled(cloud(40, 3, 6), 3), 3}}) {
    const std::size_t n = pts.size() / std::size_t(dim);
    if (witness_reference::choose_n_farthest_points(pts, dim, n, 0) != tdageom::choose_n_farthest_points(pts, dim, n, 0)) ++parted;
  }
  CHECK(parted >= 1);
}

// W1, W2, W3: the lazily materialized rows are prefixes of the full sorted
// table, entry for entry (ids and distance bits), on both the kd-tree path
// (dims 2, 3) and the selection path (other dims).
TEST(nearest_landmark_rows_are_prefixes_of_the_full_table) {
  struct Cloud { std::vector<double> pts; int dim; int landmarks; };
  const std::vector<Cloud> clouds = {
      {cloud(400, 3, 11), 3, 40},     {cloud(400, 2, 12), 2, 37},
      {cloud(100, 1, 13), 1, 9},      {cloud(150, 5, 14), 5, 20},
      {grid(8, 2), 2, 16},            {grid(5, 3), 3, 30},
      {doubled(cloud(60, 3, 15), 3), 3, 50},
      {std::vector<double>(30, 0.0), 3, 4},
      {cloud(300, 3, 16, 1e-6), 3, 25},
      {cloud(300, 3, 17, 1, 1e6), 3, 25},
  };
  for (const auto& c : clouds) {
    const auto landmarks = tdageom::choose_n_farthest_points(c.pts, c.dim, std::size_t(c.landmarks), 0);
    const auto table = tdageom::nearest_landmark_table(c.pts, c.dim, landmarks);
    tdageom::detail_witness::NearestLandmarkRows rows(c.pts, c.dim, landmarks, 1);
    for (std::size_t w = 0; w < table.size(); ++w) {
      // Read the rows out of order and past the end, as the enumeration may.
      const std::size_t want = table[w].size();
      CHECK(!rows.has(w, want + 3));
      for (std::size_t i = want; i-- > 0;) {
        CHECK(rows.has(w, i));
        CHECK(rows.id(w, i) == table[w][i].first);
        CHECK(bits(rows.dist2(w, i)) == bits(table[w][i].second));
      }
    }
  }
}

// W1-W8, W13, W14: the whole builder against the reference.
TEST(witness_matches_reference_bit_for_bit) {
  const auto c300 = cloud(300, 3, 300);
  const auto c200 = cloud(200, 3, 200);
  const std::vector<Case> cases = {
      {"bench_S", c300, 3, 30, 0.05, 3},
      {"a0", c200, 3, 20, 0.0, 3},
      {"a001", c200, 3, 20, 0.01, 3},
      {"a01", c200, 3, 20, 0.1, 3},
      {"a1", c200, 3, 16, 1.0, 3},
      {"ainf", c200, 3, 10, std::numeric_limits<double>::infinity(), 3},
      {"anan", c200, 3, 10, std::numeric_limits<double>::quiet_NaN(), 3},
      {"d0", c200, 3, 12, 0.2, 0},
      {"d1", c200, 3, 12, 0.2, 1},
      {"d5", c200, 3, 12, 0.2, 5},
      {"d9_few_landmarks", c200, 3, 6, 0.5, 9},
      {"L1", c200, 3, 1, 0.5, 3},
      {"L2", c200, 3, 2, 0.5, 3},
      {"all_landmarks", cloud(40, 3, 41), 3, 40, 0.3, 3},
      {"more_landmarks_than_points", cloud(12, 3, 42), 3, 50, 0.3, 3},
      {"line_1d", cloud(80, 1, 43), 1, 12, 0.002, 2},
      {"square_2d", cloud(400, 2, 44), 2, 40, 0.01, 2},
      {"cube_4d", cloud(300, 4, 45), 4, 25, 0.05, 3},
      {"cube_5d", cloud(200, 5, 46), 5, 20, 0.1, 3},
      {"cube_8d", cloud(150, 8, 47), 8, 15, 0.2, 3},
      {"grid2d_a0", grid(7, 2), 2, 10, 0.0, 2},
      {"grid2d_a1", grid(7, 2), 2, 10, 1.0, 2},
      {"grid2d_a2_d3", grid(7, 2), 2, 10, 2.0, 3},
      {"grid3d", grid(4, 3), 3, 12, 1.0, 3},
      {"grid3d_all", grid(3, 3), 3, 27, 1.0, 3},
      {"grid4d", grid(3, 4), 4, 9, 1.0, 3},
      {"doubled", doubled(cloud(50, 3, 48), 3), 3, 15, 0.1, 3},
      {"doubled_all", doubled(cloud(10, 2, 49), 2), 2, 20, 0.2, 3},
      {"one_point", {0.5, 0.25, 0.125}, 3, 1, 1.0, 3},
      {"two_points", {0, 0, 0, 1, 1, 1}, 3, 2, 4.0, 3},
      {"identical_a0", std::vector<double>(60, 2.0), 3, 5, 0.0, 3},
      {"identical_a1", std::vector<double>(60, 2.0), 3, 5, 1.0, 3},
      {"offset_1e6", cloud(300, 3, 50, 1, 1e6), 3, 25, 0.05, 3},
      {"tiny", cloud(200, 3, 51, 1e-6), 3, 20, 1e-14, 3},
      {"negative_2d", cloud(400, 2, 52, 10, -5), 2, 40, 0.5, 2},
      {"small_relaxed", cloud(60, 3, 53), 3, 8, 3.0, 3},
      {"relaxed_2d_d4", cloud(100, 2, 54), 2, 12, 0.3, 4},
  };
  for (const auto& c : cases) CHECK(same_complex(c));
}

// W7: tens of thousands of simplices (hash growth), and a large cloud on the
// kd-tree path (the benchmark's 10,000 points / 300 landmarks are in the
// end-to-end oracle; this size keeps the sanitizer build quick).
TEST(witness_matches_reference_on_large_inputs) {
  CHECK(same_complex({"dense_d4", cloud(2000, 3, 60), 3, 100, 0.02, 4}));
  CHECK(same_complex({"many_simplices", cloud(32, 3, 61), 3, 32, 0.3, 3}));
  CHECK(same_complex({"large_kd_tree", cloud(4000, 3, 62), 3, 200, 0.008, 3}));
}

// W2: random parameters, every dimension 1..6.
TEST(witness_matches_reference_random_sweep) {
  std::mt19937_64 rng(2026);
  std::uniform_int_distribution<int> dim_d(1, 6), n_d(1, 160), lm_d(1, 30), md_d(0, 4);
  std::uniform_real_distribution<double> a_d(0.0, 1.0);
  for (int trial = 0; trial < 150; ++trial) {
    const int dim = dim_d(rng);
    const int n = n_d(rng);
    Case c{"random_" + std::to_string(trial), cloud(n, dim, rng()), dim, lm_d(rng),
           std::pow(a_d(rng), 2) * 0.15, md_d(rng)};
    if (trial % 7 == 0) c.points = doubled(c.points, dim);
    CHECK(same_complex(c));
  }
}

// The reference's own refusals, same messages (validation moved nowhere).
TEST(witness_refusals_match_reference) {
  const std::vector<double> pts = {0, 0, 0, 1, 1, 1};
  struct Bad { std::vector<double> p; int dim, lm; double a2; int md; };
  const std::vector<Bad> bad = {
      {pts, 0, 2, 1.0, 2}, {pts, -1, 2, 1.0, 2}, {{0, 0, 0, 1, 1}, 3, 2, 1.0, 2},
      {pts, 3, 0, 1.0, 2}, {pts, 3, 2, -1.0, 2}, {pts, 3, 2, 1.0, -1}, {{}, 3, 2, 1.0, 2},
  };
  for (const auto& b : bad) {
    std::string want, got;
    try { witness_reference::euclidean_weak_witness_complex(b.p, b.dim, b.lm, b.a2, b.md); } catch (const std::exception& e) { want = e.what(); }
    try { tdageom::euclidean_weak_witness_complex(b.p, b.dim, b.lm, b.a2, b.md); } catch (const std::exception& e) { got = e.what(); }
    CHECK(!want.empty());
    CHECK(got == want);
  }
}
