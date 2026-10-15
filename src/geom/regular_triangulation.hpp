// Regular (weighted Delaunay) triangulations for the weighted alpha,
// Delaunay–Čech and k-fold cover builders: the Rust triangulations of
// rust/tda-core/src/triangulation (exact predicates, Simulation of
// Simplicity), called through the C ABI of rust/tda-core-c
// (src/triangulation.rs), which the module links. They replaced the vendored
// Geogram Delaunay PSM's "BPOW" (3D) and "BPOW2d" (2D) on 2026-10-15. In 3D
// the output is Geogram's wherever Geogram's was a function of its input
// (the wrapper steps moved into Rust operation for operation, with Geogram's
// tie rule); in 2D the tie rule is a consistent one, not Geogram's, so on
// cocircular input the triangulation can differ from Geogram's (which
// depended on its insertion order there). Geogram's outputs on 1,300 inputs
// are recorded fixtures of rust/tda-core/tests/triangulation_geogram.rs.
//
// Input: flat [x, y, z, w] (3D) or [u, v, w] (2D) per point.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// The C ABI of rust/tda-core-c/src/triangulation.rs.
extern "C" {
struct TdaCells {
  std::uint32_t* cells;
  std::size_t len;
  std::size_t cap;
  char* error;
  std::size_t error_len;
  std::uint32_t status;
};
TdaCells tda_regular_triangulation_3d(const double* coords, std::size_t len, std::uint32_t flags,
                                      std::uint8_t* hidden_out);
TdaCells tda_regular_triangulation_2d(const double* coords, std::size_t len, std::uint32_t flags,
                                      std::uint8_t* hidden_out);
void tda_cells_free(TdaCells* result);
}

namespace tdageom {

struct RegularTriangulation3D {
  // Each tetrahedron as four indices into the input point array.
  std::vector<std::array<int, 4>> tets;
  // Per input vertex: 1 if the vertex is redundant (hidden) in the regular
  // triangulation, i.e. appears in no tetrahedron although n >= 4.
  std::vector<char> is_hidden;
};

namespace detail_rt {

// Flags of tda_regular_triangulation_{2,3}d (rust/tda-core-c/src/triangulation.rs).
constexpr std::uint32_t kNonNegativeWeights = 1;
constexpr std::uint32_t kDeterministicOrder = 2;

// Calls a tda_regular_triangulation_{2,3}d entry point: `arity` ids per
// cell, `stride` doubles per site; a refusal becomes std::invalid_argument
// (its message is the C++ wrapper's) or std::length_error.
template <std::size_t Arity, class Call>
std::vector<std::array<int, Arity>> triangulate_in_rust(const std::vector<double>& coords, std::size_t stride,
                                                        std::uint32_t flags, std::vector<char>& is_hidden,
                                                        Call call) {
  const std::size_t n = coords.size() / stride;
  std::vector<std::uint8_t> hidden(n, 0);
  TdaCells r = call(coords.data(), coords.size(), flags, hidden.data());
  if (r.status != 0) {
    const std::string message(r.error, r.error_len);
    const std::uint32_t status = r.status;
    tda_cells_free(&r);
    if (status == 1) throw std::invalid_argument(message);
    throw std::length_error(message);
  }
  std::vector<std::array<int, Arity>> cells;
  cells.reserve(r.len / Arity);
  for (std::size_t t = 0; t + Arity <= r.len; t += Arity) {
    std::array<int, Arity> c;
    for (std::size_t k = 0; k < Arity; ++k) c[k] = int(r.cells[t + k]);
    cells.push_back(c);
  }
  tda_cells_free(&r);
  is_hidden.assign(hidden.begin(), hidden.end());
  return cells;
}

// Shared body of the 3D entry points: the Rust triangulation
// (tda_core::triangulation::regular_triangulation_3d, whose documentation
// gives the steps). `require_non_negative_weights` keeps the historical guard
// on the weighted-alpha path; the order-k mosaic path (kfold_cover.hpp) needs
// the same triangulation for the non-positive weights of Edelsbrunner–Osang's
// Algorithm 1, which are mathematically just as valid (the BPOW lifting only
// needs W >= max(w)). `deterministic_order`: Morton insertion order, whose
// rank is then each site's priority in the symbolic perturbation (otherwise
// the input index is). Sites at one position are merged onto the one of
// largest weight (the smallest index on a tie); the others are reported
// hidden.
inline RegularTriangulation3D regular_triangulation_3d_impl(
    const std::vector<double>& coords, bool require_non_negative_weights,
    bool deterministic_order) {
  const std::uint32_t flags = (require_non_negative_weights ? kNonNegativeWeights : 0) |
                              (deterministic_order ? kDeterministicOrder : 0);
  RegularTriangulation3D result;
  result.tets = triangulate_in_rust<4>(coords, 4, flags, result.is_hidden, tda_regular_triangulation_3d);
  return result;
}

}  // namespace detail_rt

// Weighted-alpha entry point. The perturbation priority is the input index
// (Geogram received the rows in input order on this path), so the output is
// the one Geogram gave wherever Geogram's was a function of its input. At a
// repeated position the heaviest copy is the vertex; Geogram kept the copy
// its randomized order met first, whatever the weights.
inline RegularTriangulation3D regular_triangulation_3d(
    const std::vector<double>& coords) {
  return detail_rt::regular_triangulation_3d_impl(coords, true, false);
}

// Same triangulation, with the weight sign guard lifted. Weights may be any
// finite real; the regular triangulation is invariant under a uniform weight
// shift, so Geogram's BPOW lifting t_i = sqrt(W - w_i) with W = max(w) stays
// well defined. Used by the order-k Delaunay mosaic, whose vertex weights
// wt(v) = |loc(v)|^2 - (1/j) sum |a|^2 are non-positive by Jensen: since
// 2026-10-15 only by its C++ oracle in test/native (the module's k-fold cover,
// rust/tda-core/src/kfold, calls the Rust triangulation directly).
//
// `deterministic_order` (on by default): Morton order and the Morton rank as
// perturbation priority, the order Geogram was given on this path.
inline RegularTriangulation3D regular_triangulation_3d_real_weights(
    const std::vector<double>& coords, bool deterministic_order = true) {
  return detail_rt::regular_triangulation_3d_impl(coords, false,
                                                  deterministic_order);
}

// Unweighted Delaunay triangulation of [x, y, z, w] sites with all weights
// equal (the Delaunay–Čech builder passes w = 0): Morton order and priority;
// repeated sites, all of one weight, keep their first copy (the others are
// reported hidden).
inline RegularTriangulation3D delaunay_triangulation_3d(const std::vector<double>& coords) {
  return detail_rt::regular_triangulation_3d_impl(coords, true, true);
}

struct RegularTriangulation2D {
  // Each triangle as three indices into the input point array.
  std::vector<std::array<int, 3>> tris;
  std::vector<char> is_hidden;
};

// Weighted (regular) 2D triangulation of [u, v, w] sites, weights
// non-negative: the same steps as in 3D (centring, the BPOW lifting, the
// heaviest copy of a repeated position, Morton order), with a consistent tie
// rule (rust/tda-core/src/triangulation/predicates2.rs). Used by the
// lower-dimensional alpha path after projecting a coplanar 3D cloud onto its
// affine hull (input index as priority) and by the Delaunay–Čech builder on
// 2D and coplanar input with `deterministic_order` (Morton rank as
// priority).
inline RegularTriangulation2D regular_triangulation_2d(const std::vector<double>& coords,
                                                       bool deterministic_order = false) {
  RegularTriangulation2D result;
  result.tris = detail_rt::triangulate_in_rust<3>(coords, 3, deterministic_order ? detail_rt::kDeterministicOrder : 0,
                                                  result.is_hidden, tda_regular_triangulation_2d);
  return result;
}

}  // namespace tdageom
