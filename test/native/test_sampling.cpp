// TDD tests for src/geom/sampling.hpp — CGAL-free farthest-point sampling
// (bit-compatible port of GUDHI's choose_n_farthest_points, which is MIT)
// and the nearest-landmark table consumed by GUDHI's kernel-free
// Witness_complex.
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
  // Next: maximizes min distance to {0, 5} -> x in {2, 3}, both give 2.
  CHECK(lm[2] == 2 || lm[2] == 3);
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

TEST(fps_zero_landmarks_returns_empty) {
  // Regression: previously an infinite loop with an out-of-bounds read.
  const auto lm = choose_n_farthest_points({0, 0, 0, 1, 0, 0}, 3, 0, 0);
  CHECK(lm.empty());
}
