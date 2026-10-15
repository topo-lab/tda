// ORACLE (test/native only). Until 2026-10-15 this file was src/geom/sampling.hpp
// and part of the module; the module now runs its Rust port,
// rust/tda-core/src/geometry/sampling.rs, which gives the same bits
// (test_rust_geometry.cpp compares them). Kept unchanged below as the
// reference of the native tests.
//
// Subsampling for the witness complex path.
//
//   choose_n_farthest_points — farthest-point sampling (T. F. Gonzalez,
//     "Clustering to minimize the maximum intercluster distance", Theoret.
//     Comput. Sci. 38, 1985; the greedy permutation): the first landmark is
//     the starting point, and each next one is a point not chosen yet whose
//     distance to the landmarks chosen so far is largest; among several such
//     points, the one with the smallest index. Distances are squared
//     Euclidean, each computed as (point - landmark) per coordinate, squared,
//     summed in coordinate order, and a point's distance to the chosen set
//     is lowered with every new landmark (so it is the minimum over them).
//     The code is an edited port of GUDHI 3.11.0's choose_n_farthest_points
//     (include/gudhi/choose_n_farthest_points.h; Siargey Kachanovich and Marc
//     Glisse, Copyright (C) 2016 Inria; MIT, notice below): the same
//     dist_to_L and final_size, the same opening sequence, and the same
//     swap-remove table of the points not chosen yet. Since 2026-10-05 ties
//     go to the smallest index (GUDHI's scan takes the first slot, an order of
//     its own), the coordinates are kept per axis in slot order, and one pass
//     both lowers the distances and finds the farthest point; the distances
//     are the same, so only inputs with exactly equal largest distances
//     (grids, repeated points) can get other landmarks than GUDHI's.
//   nearest_landmark_table — per-witness landmarks sorted by squared
//     distance (ties by landmark id). The witness builder reads the same rows
//     lazily (witness_complex.hpp, NearestLandmarkRows); this full table is
//     their reference.
//
// GUDHI's licence, which applies to the port of choose_n_farthest_points
// (the file it comes from carries "Copyright (C) 2016 Inria" and refers to
// this licence):
//
//   MIT License
//
//   Copyright (c) 2014-2019 The GUDHI developers.
//
//   Permission is hereby granted, free of charge, to any person obtaining a
//   copy of this software and associated documentation files (the
//   "Software"), to deal in the Software without restriction, including
//   without limitation the rights to use, copy, modify, merge, publish,
//   distribute, sublicense, and/or sell copies of the Software, and to permit
//   persons to whom the Software is furnished to do so, subject to the
//   following conditions:
//
//   The above copyright notice and this permission notice shall be included
//   in all copies or substantial portions of the Software.
//
//   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
//   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
//   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN
//   NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
//   DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
//   OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE
//   USE OR OTHER DEALINGS IN THE SOFTWARE.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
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

namespace detail_sampling {

// One round of farthest-point sampling over the slots [0, size) of the points
// not chosen yet: lower each slot's distance to the chosen set by its distance
// to `latest`, and return the slot of the largest distance, the smallest
// point index (`index[slot]`) among equal ones. `coords` holds coordinate d of
// slot r at coords[d * stride + r]. D is the dimension when fixed at compile
// time, 0 when it is `dim`.
template <int D>
inline std::size_t farthest_point_round(const double* coords, std::size_t stride, std::size_t size,
                                        int dim, const double* latest, double* dist_to_L,
                                        const std::uint32_t* index) {
  const int dims = D > 0 ? D : dim;
  std::size_t best = 0;
  double best_dist = 0;
  for (std::size_t r = 0; r < size; ++r) {
    double d2 = 0;
    for (int d = 0; d < dims; ++d) {
      const double diff = coords[std::size_t(d) * stride + r] - latest[d];
      d2 += diff * diff;
    }
    double di = dist_to_L[r];
    if (d2 < di) {
      di = d2;
      dist_to_L[r] = d2;
    }
    if (r == 0 || di > best_dist || (di == best_dist && index[r] < index[best])) {
      best_dist = di;
      best = r;
    }
  }
  return best;
}

}  // namespace detail_sampling

// Indices (into the point array) of `n_landmarks` points chosen by
// farthest-point sampling from `starting_point` (see the top of this file),
// clamped to the number of points.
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

  // One slot per point not chosen yet: its index, its coordinates (by axis)
  // and its distance to the chosen set. A chosen point's slot is filled with
  // the last slot's point; the slot order never decides anything, since a
  // tie goes to the smallest point index.
  std::vector<double> coords(n * std::size_t(dim));
  std::vector<double> dist_to_L(n);
  std::vector<std::uint32_t> index(n);
  std::size_t size = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (i == starting_point) continue;
    for (int d = 0; d < dim; ++d) coords[std::size_t(d) * n + size] = point(i)[d];
    dist_to_L[size] = detail_sampling::dist2(point(i), point(starting_point), dim);
    index[size] = static_cast<std::uint32_t>(i);
    ++size;
  }
  std::size_t latest = starting_point;
  for (std::size_t nb = 1; nb < final_size; ++nb) {
    const double* at = point(latest);
    std::size_t r;
    switch (dim) {
      case 1:
        r = detail_sampling::farthest_point_round<1>(coords.data(), n, size, dim, at, dist_to_L.data(), index.data());
        break;
      case 2:
        r = detail_sampling::farthest_point_round<2>(coords.data(), n, size, dim, at, dist_to_L.data(), index.data());
        break;
      case 3:
        r = detail_sampling::farthest_point_round<3>(coords.data(), n, size, dim, at, dist_to_L.data(), index.data());
        break;
      default:
        r = detail_sampling::farthest_point_round<0>(coords.data(), n, size, dim, at, dist_to_L.data(), index.data());
        break;
    }
    latest = index[r];
    landmarks.push_back(int(latest));
    --size;
    if (r != size) {
      index[r] = index[size];
      dist_to_L[r] = dist_to_L[size];
      for (int d = 0; d < dim; ++d) coords[std::size_t(d) * n + r] = coords[std::size_t(d) * n + size];
    }
  }
  return landmarks;
}

// For each witness, all landmarks as (landmark id, squared distance) sorted
// ascending by distance, ties by landmark id. Landmark ids are positions in
// `landmarks`.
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
