// CGAL-free subsampling utilities for the witness complex path.
//
//   choose_n_farthest_points — port of GUDHI's algorithm of the same name
//     (GUDHI 3.11.0, MIT, gudhi/choose_n_farthest_points.h), operating on
//     flat coordinates with squared Euclidean distance instead of a CGAL
//     kernel functor. The swap-remove bookkeeping is replicated exactly so
//     landmark selection (including tie-breaking) matches GUDHI's output bit
//     for bit. GUDHI updates the distances and then scans for the maximum in
//     two passes, reading each remaining point through an index; here the
//     remaining points' coordinates are kept in slot order, one array per
//     coordinate (moved along with the swap-remove), and both steps happen
//     in one pass. Every distance is computed as before (point minus latest
//     landmark per coordinate, squared, summed in coordinate order) and the
//     maximum is the first slot holding the largest distance, as GUDHI's
//     strict `>` scan from slot 0 picks it.
//   nearest_landmark_table — per-witness landmarks sorted by squared
//     distance, the input GUDHI's kernel-free Witness_complex consumes. The
//     witness builder reads the same rows lazily (witness_complex.hpp,
//     NearestLandmarkRows); this full table is their reference.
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

// One round of farthest-point sampling over slots [0, size): lower each
// slot's distance to the landmark set by its distance to `latest` and return
// the first slot holding the largest distance. `coords` holds coordinate d of
// slot i at coords[d * stride + i]. D is the dimension when fixed at compile
// time, 0 when it is `dim`.
namespace detail_sampling {
template <int D>
inline std::size_t farthest_point_round(const double* coords, std::size_t stride,
                                        int dim, std::size_t size,
                                        const double* latest,
                                        double* dist_to_L) {
  const int dims = D > 0 ? D : dim;
  std::size_t curr_max_w = 0;
  double curr_max_dist = 0;
  for (std::size_t i = 0; i < size; ++i) {
    double curr_dist = 0;
    for (int d = 0; d < dims; ++d) {
      const double diff = coords[std::size_t(d) * stride + i] - latest[d];
      curr_dist += diff * diff;
    }
    double di = dist_to_L[i];
    if (curr_dist < di) {
      di = curr_dist;
      dist_to_L[i] = curr_dist;
    }
    if (i == 0 || di > curr_max_dist) {
      curr_max_dist = di;
      curr_max_w = i;
    }
  }
  return curr_max_w;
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
  // latest landmark's slot is filled by swapping in the last slot (and its
  // coordinates and distance with it).
  std::vector<std::size_t> points(n);
  std::vector<double> dist_to_L(n);
  std::vector<double> coords(n * std::size_t(dim));
  for (std::size_t i = 0; i < n; ++i) {
    points[i] = i;
    dist_to_L[i] = detail_sampling::dist2(point(i), point(starting_point), dim);
    for (int d = 0; d < dim; ++d) coords[std::size_t(d) * n + i] = point(i)[d];
  }
  std::size_t curr_max_w = starting_point;
  std::size_t size = n;

  for (std::size_t nb = 1; nb < final_size; ++nb) {
    const std::size_t latest_landmark = points[curr_max_w];
    const std::size_t last = size - 1;
    if (curr_max_w != last) {
      points[curr_max_w] = points[last];
      dist_to_L[curr_max_w] = dist_to_L[last];
      for (int d = 0; d < dim; ++d) {
        coords[std::size_t(d) * n + curr_max_w] = coords[std::size_t(d) * n + last];
      }
    }
    --size;

    const double* latest = point(latest_landmark);
    switch (dim) {
      case 1:
        curr_max_w = detail_sampling::farthest_point_round<1>(coords.data(), n, dim, size, latest, dist_to_L.data());
        break;
      case 2:
        curr_max_w = detail_sampling::farthest_point_round<2>(coords.data(), n, dim, size, latest, dist_to_L.data());
        break;
      case 3:
        curr_max_w = detail_sampling::farthest_point_round<3>(coords.data(), n, dim, size, latest, dist_to_L.data());
        break;
      default:
        curr_max_w = detail_sampling::farthest_point_round<0>(coords.data(), n, dim, size, latest, dist_to_L.data());
        break;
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
