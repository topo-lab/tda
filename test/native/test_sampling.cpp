// TDD tests for src/geom/sampling.hpp — farthest-point sampling (the greedy
// permutation of Gonzalez 1985, ties to the smallest index) and the
// nearest-landmark table of the witness complex.
//
// Failure list for the rewrite from the definition (2026-10-05):
//   S1 a landmark that is not farthest from the chosen set, or a chosen point
//      chosen again (repeated points have distance 0 to the set)
//   S2 a tie (equal largest distance) not broken by the smallest index
//   S3 distances computed otherwise than (point - landmark) squared, summed in
//      coordinate order, so a different point wins on rounding
//   S4 dimensions 1, 2, 3 (compile-time paths) and others agree
//   S5 clamping, n = 1, starting points other than 0
#include "tdd.hpp"

#include "../../src/geom/sampling.hpp"

#include <cmath>
#include <cstdint>
#include <vector>

using tdageom::choose_n_farthest_points;
using tdageom::nearest_landmark_table;

namespace {
struct Rng {
  std::uint64_t s = 314159265ull;
  double next() {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return static_cast<double>(static_cast<std::int64_t>(s)) /
           static_cast<double>(INT64_MAX);
  }
};
}  // namespace

TEST(fps_line_picks_extremes_first) {
  // Points on a line at x = 0, 1, 2, ..., 5; start at index 0.
  std::vector<double> pts;
  for (int i = 0; i <= 5; ++i) pts.insert(pts.end(), {double(i), 0.0, 0.0});
  const auto lm = choose_n_farthest_points(pts, 3, 3, 0);
  CHECK(lm.size() == 3);
  CHECK(lm[0] == 0);
  CHECK(lm[1] == 5);  // farthest from 0
  // Next: maximizes min distance to {0, 5} -> x in {2, 3}, both give 2: the
  // smaller index.
  CHECK(lm[2] == 2);
}

TEST(fps_landmark_count_clamped) {
  const std::vector<double> pts = {0, 0, 0,  1, 0, 0};
  const auto lm = choose_n_farthest_points(pts, 3, 10, 0);
  CHECK(lm.size() == 2);
}

TEST(fps_greedy_property_random) {
  // Each landmark (after the first) maximizes the min distance to the
  // previously chosen ones over the remaining points.
  Rng rng;
  const int n = 40, dim = 3;
  std::vector<double> pts;
  for (int i = 0; i < n * dim; ++i) pts.push_back(rng.next() * 3);
  const auto lm = choose_n_farthest_points(pts, dim, 12, 0);
  CHECK(lm.size() == 12);
  auto d2 = [&](int a, int b) {
    double s = 0;
    for (int d = 0; d < dim; ++d) {
      const double diff = pts[a * dim + d] - pts[b * dim + d];
      s += diff * diff;
    }
    return s;
  };
  for (std::size_t k = 1; k < lm.size(); ++k) {
    double chosen_min = 1e300;
    for (std::size_t j = 0; j < k; ++j) chosen_min = std::min(chosen_min, d2(lm[k], lm[j]));
    for (int p = 0; p < n; ++p) {
      bool already = false;
      for (std::size_t j = 0; j < k; ++j) already = already || lm[j] == p;
      if (already) continue;
      double p_min = 1e300;
      for (std::size_t j = 0; j < k; ++j) p_min = std::min(p_min, d2(p, lm[j]));
      CHECK(p_min <= chosen_min + 1e-12);
    }
  }
}

TEST(fps_deterministic) {
  Rng rng;
  std::vector<double> pts;
  for (int i = 0; i < 60; ++i) pts.push_back(rng.next());
  const auto a = choose_n_farthest_points(pts, 3, 8, 0);
  const auto b = choose_n_farthest_points(pts, 3, 8, 0);
  CHECK(a == b);
}

TEST(nlt_sorted_and_complete) {
  Rng rng;
  const int n = 25, dim = 3;
  std::vector<double> pts;
  for (int i = 0; i < n * dim; ++i) pts.push_back(rng.next() * 2);
  const std::vector<int> landmarks = {3, 7, 11, 19};
  const auto table = nearest_landmark_table(pts, dim, landmarks);
  CHECK(table.size() == std::size_t(n));
  for (int w = 0; w < n; ++w) {
    const auto& row = table[w];
    CHECK(row.size() == landmarks.size());
    for (std::size_t k = 0; k < row.size(); ++k) {
      // Landmark ids are positions in the landmark list.
      CHECK(row[k].first >= 0 && row[k].first < int(landmarks.size()));
      // Distances ascend and match the actual squared distance.
      double s = 0;
      for (int d = 0; d < dim; ++d) {
        const double diff =
            pts[w * dim + d] - pts[landmarks[row[k].first] * dim + d];
        s += diff * diff;
      }
      CHECK_CLOSE(row[k].second, s, 1e-12);
      if (k > 0) CHECK(row[k - 1].second <= row[k].second + 1e-15);
    }
  }
}

TEST(nlt_invalid_landmark_index_throws) {
  CHECK_THROWS(nearest_landmark_table({0, 0, 0, 1, 0, 0}, 3, {99}));
  CHECK_THROWS(nearest_landmark_table({0, 0, 0, 1, 0, 0}, 3, {-1}));
}

namespace {
// Squared distance as the sampler computes it: (a - b) per coordinate.
double d2(const std::vector<double>& p, int dim, std::size_t a, std::size_t b) {
  double s = 0;
  for (int d = 0; d < dim; ++d) {
    const double t = p[a * std::size_t(dim) + std::size_t(d)] - p[b * std::size_t(dim) + std::size_t(d)];
    s += t * t;
  }
  return s;
}

// The definition, checked naively: each landmark after the first is a point
// not chosen yet whose distance to the chosen set (the minimum over it) is
// largest, the smallest such index.
bool is_greedy_permutation(const std::vector<double>& p, int dim, std::size_t start,
                           const std::vector<int>& lm, std::size_t want) {
  const std::size_t n = p.size() / std::size_t(dim);
  if (lm.size() != want || lm.empty() || std::size_t(lm[0]) != start) return false;
  std::vector<char> chosen(n, 0);
  chosen[start] = 1;
  for (std::size_t k = 1; k < lm.size(); ++k) {
    std::size_t best = n;
    double best_d = -1;
    for (std::size_t i = 0; i < n; ++i) {
      if (chosen[i]) continue;
      double m = d2(p, dim, i, start);
      for (std::size_t j = 1; j < k; ++j) {
        const double t = d2(p, dim, i, std::size_t(lm[j]));
        if (t < m) m = t;
      }
      if (best == n || m > best_d) {
        best = i;
        best_d = m;
      }
    }
    if (std::size_t(lm[k]) != best) return false;
    chosen[best] = 1;
  }
  return true;
}
}  // namespace

TEST(fps_is_the_greedy_permutation_with_smallest_index_ties) {
  // S1-S5: grids (exact ties), repeated and identical points, random clouds,
  // dimensions 1 to 5, several starts and counts.
  std::vector<std::pair<std::vector<double>, int>> clouds;
  for (int dim : {1, 2, 3, 4, 5}) {
    Rng rng;
    std::vector<double> r;
    for (int i = 0; i < 40 * dim; ++i) r.push_back(rng.next());
    clouds.push_back({r, dim});
  }
  {
    std::vector<double> g;  // 6 x 6 integer grid
    for (int y = 0; y < 6; ++y) for (int x = 0; x < 6; ++x) g.insert(g.end(), {double(x), double(y)});
    clouds.push_back({g, 2});
    std::vector<double> g3;  // 3 x 3 x 3 grid
    for (int z = 0; z < 3; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 3; ++x) g3.insert(g3.end(), {double(x), double(y), double(z)});
    clouds.push_back({g3, 3});
    std::vector<double> dup;  // every point twice
    Rng rng;
    for (int i = 0; i < 15; ++i) {
      const double a = rng.next(), b = rng.next();
      dup.insert(dup.end(), {a, b, a, b});
    }
    clouds.push_back({dup, 2});
    clouds.push_back({std::vector<double>(30, 1.5), 3});  // ten identical points
  }
  int checked = 0;
  for (const auto& [pts, dim] : clouds) {
    const std::size_t n = pts.size() / std::size_t(dim);
    for (std::size_t want : {std::size_t(1), std::size_t(2), std::size_t(5), n / 2, n, n + 3}) {
      for (std::size_t start : {std::size_t(0), n / 3, n - 1}) {
        const auto lm = choose_n_farthest_points(pts, dim, want, start);
        CHECK(is_greedy_permutation(pts, dim, start, lm, std::min(want, n)));
        ++checked;
      }
    }
  }
  CHECK(checked == 9 * 6 * 3);
}

TEST(fps_zero_landmarks_returns_empty) {
  // Regression: previously an infinite loop with an out-of-bounds read.
  const auto lm = choose_n_farthest_points({0, 0, 0, 1, 0, 0}, 3, 0, 0);
  CHECK(lm.empty());
}
