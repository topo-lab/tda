// A simplex tree as the twist reducer (twist_persistence.hpp) reads a
// filtered complex.
//
// Works on any type with the interface of GUDHI's Gudhi::Simplex_tree with
// keys (store_key): complex_simplex_range, filtration_simplex_range,
// assign_key / key, dimension, filtration, boundary_simplex_range. No GUDHI
// header is included here; persistent_cohomology.cpp instantiates it with
// Gudhi::Simplex_tree<>, and test/native/test_tree_persistence.cpp checks it
// against GUDHI's Persistent_cohomology on the same trees.
//
// What it reproduces, so that persistence_diagram() lists the pairs GUDHI's
// Persistent_cohomology lists for the tree (twist_persistence.hpp):
//   - the order: filtration_simplex_range(), i.e. GUDHI's
//     Simplex_tree::initialize_filtration (value, then reverse lexicographic
//     order of the decreasing vertex lists; GUDHI 3.11.0,
//     include/gudhi/Simplex_tree.h, is_before_in_filtration);
//   - the keys: position in that order, as Persistent_cohomology's
//     constructor assigns them (the H0 transcription depends on them);
//   - the facets: boundary_simplex_range(), GUDHI's boundary order (facet j
//     omits the j-th largest vertex), as keys.
// A NaN value is refused before the tree is sorted: with it
// is_before_in_filtration is not a strict weak order (undefined behaviour).
#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>

#include "twist_persistence.hpp"

namespace tdageom {

template <class SimplexTree>
FilteredComplex filtered_complex_of(SimplexTree& simplex_tree) {
  for (auto sh : simplex_tree.complex_simplex_range()) {
    if (std::isnan(simplex_tree.filtration(sh))) throw std::invalid_argument("a filtration value is NaN");
  }
  const auto& range = simplex_tree.filtration_simplex_range();
  const std::size_t n = range.size();
  if (n >= std::size_t(std::numeric_limits<std::uint32_t>::max())) {
    throw std::length_error("the complex has more than 2^32 - 2 simplices");
  }
  FilteredComplex cx;
  cx.dimensions.reserve(n);
  cx.values.reserve(n);
  cx.facet_offsets.reserve(n + 1);
  std::uint32_t key = 0;
  for (auto sh : range) simplex_tree.assign_key(sh, key++);
  cx.facet_offsets.push_back(0);
  for (auto sh : range) {
    const int d = simplex_tree.dimension(sh);
    cx.dimensions.push_back(static_cast<std::uint8_t>(d));
    cx.values.push_back(simplex_tree.filtration(sh));
    if (d > 0) {
      for (auto facet : simplex_tree.boundary_simplex_range(sh)) {
        cx.facets.push_back(static_cast<std::uint32_t>(simplex_tree.key(facet)));
      }
    }
    cx.facet_offsets.push_back(static_cast<std::uint32_t>(cx.facets.size()));
  }
  return cx;
}

}  // namespace tdageom
