// FROZEN REFERENCE. Do not edit, do not "fix".
//
// This is src/geom/sampling.hpp and src/geom/witness_complex.hpp as they
// stood at 07d79435 (feat/engine-routing, 2026-10-05), the witness path that
// the kd-tree / hash-map rewrite replaced. test_witness_fast.cpp compares the
// shipped builder against it, simplex for simplex and bit for bit. The only
// change is the namespace (tdageom -> witness_reference), so both can be
// included in one test.
//
// Test-only, not in the npm package. Its enumeration and farthest-point
// sampling are transcriptions of GUDHI 3.11.0 (Witness_complex.h,
// Witness_complex/all_faces_in.h, Active_witness/Active_witness.h,
// subsampling/choose_n_farthest_points.h; since 2026-10-05 the shipped
// enumeration is written from the definitions, and the shipped sampling is an
// edited port with another tie rule), so GUDHI's licence applies to it:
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
#include <limits>
#include <list>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace witness_reference {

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

}  // namespace witness_reference

namespace witness_reference {

struct WitnessSimplex {
  std::vector<int> vertices;  // ascending landmark ids
  double filtration = 0;
};

namespace detail_witness {

// The subset of the SimplicialComplexForWitness concept that
// Witness_complex::create_complex actually calls, with Simplex_tree's
// semantics for each (gudhi/Simplex_tree.h):
//   find()          — sorts a copy of the range before looking it up
//   insert_simplex() — sorts a copy; if the simplex is already present its
//                      filtration is lowered when the new value is strictly
//                      smaller and otherwise left alone
//   filtration()    — value of an existing simplex
//   null_simplex()  — the not-found handle
class SimplexMap {
 public:
  using Map = std::map<std::vector<int>, double>;
  using Handle = Map::iterator;

  Handle null_simplex() { return simplices_.end(); }

  Handle find(const std::vector<int>& simplex) {
    if (simplex.empty()) return null_simplex();
    key_ = simplex;
    std::sort(key_.begin(), key_.end());
    return simplices_.find(key_);
  }

  double filtration(Handle h) const { return h->second; }

  void insert_simplex(const std::vector<int>& simplex, double filtration) {
    if (simplex.empty()) return;
    key_ = simplex;
    std::sort(key_.begin(), key_.end());
    const auto it = simplices_.find(key_);
    if (it == simplices_.end()) {
      simplices_.emplace(key_, filtration);
    } else if (it->second > filtration) {
      // Simplex_tree::insert_simplex_raw lowers, never raises.
      it->second = filtration;
    }
  }

  std::size_t num_vertices() const {
    std::size_t n = 0;
    for (const auto& kv : simplices_) {
      if (kv.first.size() == 1) ++n;
    }
    return n;
  }

  const Map& simplices() const { return simplices_; }

 private:
  Map simplices_;
  std::vector<int> key_;  // scratch, reused to keep find/insert allocation-free
};

// gudhi/Witness_complex/all_faces_in.h
inline bool all_faces_in(const std::vector<int>& simplex,
                         double* filtration_value, SimplexMap& sc) {
  if (simplex.size() == 1) return true;  // Add vertices unconditionally

  std::vector<int> facet;
  facet.reserve(simplex.size() - 1);
  for (std::size_t not_i = 0; not_i < simplex.size(); ++not_i) {
    facet.clear();
    for (std::size_t i = 0; i < simplex.size(); ++i) {
      if (i != not_i) facet.push_back(simplex[i]);
    }
    const auto facet_sh = sc.find(facet);
    if (facet_sh == sc.null_simplex()) {
      return false;
    } else if (sc.filtration(facet_sh) > *filtration_value) {
      *filtration_value = sc.filtration(facet_sh);
    }
  }
  return true;
}

using LandmarkRow = std::vector<std::pair<int, double>>;
using RowIterator = LandmarkRow::const_iterator;

// gudhi/Witness_complex.h :: Witness_complex::add_all_faces_of_dimension
//
// `norelax_dist2` is passed by value on purpose: GUDHI does the same, so a
// deeper level's updates do not leak back into the caller's loop.
inline bool add_all_faces_of_dimension(int dim, double alpha2,
                                       double norelax_dist2,
                                       RowIterator curr_l,
                                       std::vector<int>& simplex,
                                       SimplexMap& sc, RowIterator end) {
  if (curr_l == end) return false;
  bool will_be_active = false;
  RowIterator l_it = curr_l;
  if (dim > 0) {
    for (; l_it != end && l_it->second - alpha2 <= norelax_dist2; ++l_it) {
      simplex.push_back(l_it->first);
      if (sc.find(simplex) != sc.null_simplex()) {
        RowIterator next_it = l_it;
        will_be_active = add_all_faces_of_dimension(dim - 1, alpha2,
                                                    norelax_dist2, ++next_it,
                                                    simplex, sc, end) ||
                         will_be_active;
      }
      simplex.pop_back();
      // If norelax_dist is infinity, change to first omitted distance
      if (l_it->second <= norelax_dist2) norelax_dist2 = l_it->second;
    }
  } else if (dim == 0) {
    for (; l_it != end && l_it->second - alpha2 <= norelax_dist2; ++l_it) {
      simplex.push_back(l_it->first);
      double filtration_value = 0;
      // if norelax_dist is infinite, relaxation is 0.
      if (l_it->second > norelax_dist2) {
        filtration_value = l_it->second - norelax_dist2;
      }
      if (all_faces_in(simplex, &filtration_value, sc)) {
        will_be_active = true;
        sc.insert_simplex(simplex, filtration_value);
      }
      simplex.pop_back();
      // If norelax_dist is infinity, change to first omitted distance
      // (note the strict `<` here vs `<=` above — GUDHI's asymmetry, kept).
      if (l_it->second < norelax_dist2) norelax_dist2 = l_it->second;
    }
  }
  return will_be_active;
}

}  // namespace detail_witness

// Weak witness complex over an explicit landmark set.
//
// `landmark_table` is one row per witness, each row listing (landmark id,
// squared distance) ascending by distance — the shape sampling.hpp's
// nearest_landmark_table produces. Vertex ids in the result are landmark ids,
// i.e. positions in the landmark list.
//
// gudhi/Witness_complex.h :: Witness_complex::create_complex
inline std::vector<WitnessSimplex> weak_witness_complex_from_table(
    const std::vector<detail_witness::LandmarkRow>& landmark_table,
    double max_alpha_square, int max_simplex_dimension) {
  if (max_alpha_square < 0) {
    throw std::invalid_argument(
        "weak_witness_complex: squared relaxation parameter must be "
        "non-negative");
  }
  if (max_simplex_dimension < 0) {
    throw std::invalid_argument(
        "weak_witness_complex: max_simplex_dimension must be non-negative");
  }
  const std::size_t limit_dimension =
      static_cast<std::size_t>(max_simplex_dimension);

  detail_witness::SimplexMap complex;

  // GUDHI keeps the still-witnessing witnesses in a std::list and erases in
  // place, which preserves the relative order of the survivors across rounds.
  std::list<const detail_witness::LandmarkRow*> active_witnesses;
  for (const auto& row : landmark_table) active_witnesses.push_back(&row);

  std::size_t k = 0;  // current dimension in iterative construction
  while (!active_witnesses.empty() && k <= limit_dimension) {
    auto aw_it = active_witnesses.begin();
    std::vector<int> simplex;
    simplex.reserve(k + 1);
    while (aw_it != active_witnesses.end()) {
      const bool ok = detail_witness::add_all_faces_of_dimension(
          static_cast<int>(k), max_alpha_square,
          std::numeric_limits<double>::infinity(), (*aw_it)->begin(), simplex,
          complex, (*aw_it)->end());
      if (!ok) {
        // First increase the iterator and then erase the previous element
        active_witnesses.erase(aw_it++);
      } else {
        ++aw_it;
      }
    }
    ++k;
  }

  std::vector<WitnessSimplex> result;
  result.reserve(complex.simplices().size());
  for (const auto& kv : complex.simplices()) {
    WitnessSimplex s;
    s.vertices = kv.first;  // already sorted ascending
    s.filtration = kv.second;
    result.push_back(std::move(s));
  }
  return result;
}

// Full Euclidean weak witness complex from flat coordinates: deterministic
// farthest-point landmark selection seeded at index 0, then the enumeration
// above. This is the single entry point used by both the WASM bindings and
// the native tests, so they cannot drift apart.
//
// Replaces Gudhi::subsampling::choose_n_farthest_points +
// Gudhi::witness_complex::Euclidean_witness_complex<CGAL::Epick_d<...>>.
inline std::vector<WitnessSimplex> euclidean_weak_witness_complex(
    const std::vector<double>& points, int dim, int num_landmarks,
    double max_alpha_square, int max_simplex_dimension) {
  if (dim <= 0) {
    throw std::invalid_argument(
        "euclidean_weak_witness_complex: dim must be positive");
  }
  if (points.size() % static_cast<std::size_t>(dim) != 0) {
    throw std::invalid_argument(
        "euclidean_weak_witness_complex: points length must be a multiple of "
        "dim");
  }
  if (num_landmarks < 1) {
    throw std::invalid_argument(
        "euclidean_weak_witness_complex: num_landmarks must be at least 1");
  }
  const std::size_t num_points = points.size() / static_cast<std::size_t>(dim);
  if (num_points < 1) {
    throw std::invalid_argument(
        "euclidean_weak_witness_complex: need at least 1 point");
  }

  // starting_point = 0 (rather than GUDHI's random_starting_point) keeps
  // landmark selection reproducible for identical input.
  const std::vector<int> landmarks = choose_n_farthest_points(
      points, dim, static_cast<std::size_t>(num_landmarks),
      /*starting_point=*/0);
  if (landmarks.empty()) {
    throw std::runtime_error(
        "euclidean_weak_witness_complex: landmark selection produced no "
        "landmarks");
  }

  const auto table = nearest_landmark_table(points, dim, landmarks);
  return weak_witness_complex_from_table(table, max_alpha_square,
                                         max_simplex_dimension);
}

}  // namespace witness_reference
