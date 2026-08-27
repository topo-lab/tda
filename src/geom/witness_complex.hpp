// Permissive (CGAL-free) Euclidean weak witness complex.
//
// GUDHI's witness complex is already CGAL-free in its core: only
// `Gudhi::witness_complex::Euclidean_witness_complex` touches CGAL, and it
// touches it for one thing — a CGAL kd-tree over the landmarks whose
// `incremental_nearest_neighbors(w)` yields, per witness, the landmarks in
// ascending squared-Euclidean distance. `src/geom/sampling.hpp` already
// produces exactly that table from flat coordinates, so the CGAL kernel is
// replaceable with plain arithmetic.
//
// This header transcribes the enumeration itself so the witness path carries
// no GUDHI witness/subsampling headers either (those pull in Boost's
// unordered_flat_* containers, which are the reason persistent_cohomology.cpp
// has to patch BOOST_VERSION before including them).
//
// Transcribed from GUDHI 3.11.0 (MIT), verbatim in structure:
//   - `Gudhi::witness_complex::Witness_complex::create_complex`
//     and `::add_all_faces_of_dimension`  — gudhi/Witness_complex.h
//   - `all_faces_in`                      — gudhi/Witness_complex/all_faces_in.h
//   - the per-witness landmark iteration  — gudhi/Active_witness/Active_witness.h
//     (GUDHI materializes the neighbor list lazily from the kd-tree's
//     incremental-nearest-neighbor range; the eager, fully sorted row from
//     sampling.hpp visits the same landmarks in the same order, so the two
//     agree value for value. The lazy version only avoids computing the tail
//     of the row that the traversal never reaches.)
//
// Filtration-value semantics come from the same source and are load-bearing:
//   - the relaxation of a witnessed simplex is `d(w, l) - norelax_dist2`,
//     where `norelax_dist2` is the first omitted squared distance for that
//     witness (0 while nothing has been omitted);
//   - a simplex's value is raised to the largest value among its facets
//     (`all_faces_in`), which keeps the filtration monotone;
//   - re-witnessing an existing simplex *lowers* its value but never raises
//     it, matching Gudhi::Simplex_tree::insert_simplex_raw.
//
// Weak witness variant only, as before: a landmark joins a witness's simplex
// as soon as it is within the relaxation of that witness's nearest landmarks.
// The strong variant (gudhi/Strong_witness_complex.h) is not implemented.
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

#include "sampling.hpp"

namespace tdageom {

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

}  // namespace tdageom
