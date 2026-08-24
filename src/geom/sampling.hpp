// CGAL-free subsampling utilities for the witness complex path.
//
//   choose_n_farthest_points — port of GUDHI's algorithm of the same name
//     (GUDHI is MIT), operating on flat coordinates with squared Euclidean
//     distance instead of a CGAL kernel functor. The swap-remove bookkeeping
//     is replicated exactly so landmark selection (including tie-breaking)
//     matches GUDHI's output bit for bit.
//   nearest_landmark_table — per-witness landmarks sorted by squared
//     distance, the input GUDHI's kernel-free Witness_complex consumes.
#pragma once

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace tdageom {

namespace detail_sampling {
inline double dist2(const double* a, const double* b, int dim) {
  double s = 0;
  for (int d = 0; d < dim; ++d) {
    const double diff = a[d] - b[d];
    s += diff * diff;
  }
  return s;
}
}  // namespace detail_sampling

// Returns indices (into the point array) of `n_landmarks` points chosen by
// farthest-point sampling seeded at `starting_point`. Clamped to the number
// of points.
inline std::vector<int> choose_n_farthest_points(
    const std::vector<double>& pts, int dim, std::size_t n_landmarks,
    std::size_t starting_point) {
  if (dim <= 0 || pts.size() % std::size_t(dim) != 0) {
    throw std::invalid_argument(
        "choose_n_farthest_points: pts must be a multiple of dim");
  }
  const std::size_t n = pts.size() / std::size_t(dim);
  if (starting_point >= n) {
    throw std::invalid_argument(
        "choose_n_farthest_points: starting_point out of range");
  }
  const std::size_t final_size = std::min(n_landmarks, n);
  const auto point = [&](std::size_t i) {
    return pts.data() + i * std::size_t(dim);
  };

  std::vector<int> landmarks;
  if (final_size == 0) return landmarks;
  landmarks.reserve(final_size);
  landmarks.push_back(int(starting_point));
  if (final_size == 1) return landmarks;

  // Mirrors GUDHI: `points` maps remaining slots to input indices; the
  // latest landmark's slot is filled by swapping in the last slot.
  std::vector<std::size_t> points(n);
  std::vector<double> dist_to_L(n);
  for (std::size_t i = 0; i < n; ++i) {
    points[i] = i;
    dist_to_L[i] = detail_sampling::dist2(point(i), point(starting_point), dim);
  }
  std::size_t curr_max_w = starting_point;

  for (std::size_t nb = 1; nb < final_size; ++nb) {
    const std::size_t latest_landmark = points[curr_max_w];
    const std::size_t last = points.size() - 1;
    if (curr_max_w != last) {
      points[curr_max_w] = points[last];
      dist_to_L[curr_max_w] = dist_to_L[last];
    }
    points.pop_back();

    std::size_t i = 0;
    for (const auto p : points) {
      const double curr_dist =
          detail_sampling::dist2(point(p), point(latest_landmark), dim);
      if (curr_dist < dist_to_L[i]) dist_to_L[i] = curr_dist;
      ++i;
    }
    curr_max_w = 0;
    double curr_max_dist = dist_to_L[curr_max_w];
    for (i = 1; i < points.size(); ++i) {
      if (dist_to_L[i] > curr_max_dist) {
        curr_max_dist = dist_to_L[i];
        curr_max_w = i;
      }
    }
    landmarks.push_back(int(points[curr_max_w]));
  }
  return landmarks;
}

// For each witness, all landmarks as (landmark id, squared distance) sorted
// ascending by distance. Landmark ids are positions in `landmarks`, matching
// what Gudhi::witness_complex::Witness_complex expects.
inline std::vector<std::vector<std::pair<int, double>>> nearest_landmark_table(
    const std::vector<double>& pts, int dim, const std::vector<int>& landmarks) {
  if (dim <= 0 || pts.size() % std::size_t(dim) != 0) {
    throw std::invalid_argument(
        "nearest_landmark_table: pts must be a multiple of dim");
  }
  const std::size_t n = pts.size() / std::size_t(dim);
  for (const int lm : landmarks) {
    if (lm < 0 || std::size_t(lm) >= n) {
      throw std::invalid_argument(
          "nearest_landmark_table: landmark index " + std::to_string(lm) +
          " out of range for " + std::to_string(n) + " point(s)");
    }
  }
  std::vector<std::vector<std::pair<int, double>>> table(n);
  for (std::size_t w = 0; w < n; ++w) {
    auto& row = table[w];
    row.reserve(landmarks.size());
    for (std::size_t k = 0; k < landmarks.size(); ++k) {
      row.emplace_back(int(k), detail_sampling::dist2(
          pts.data() + w * std::size_t(dim),
          pts.data() + std::size_t(landmarks[k]) * std::size_t(dim), dim));
    }
    std::stable_sort(row.begin(), row.end(),
                     [](const auto& a, const auto& b) {
                       return a.second < b.second;
                     });
  }
  return table;
}

}  // namespace tdageom
