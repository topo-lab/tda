// Weighted (regular) 3D triangulation via the vendored Geogram Delaunay PSM
// (third_party/geogram_delaunay, BSD-3-Clause). Replaces CGAL's GPL-3
// Regular_triangulation for the weighted alpha complex path.
//
// Input: flat [x, y, z, w] per point (same convention as the existing
// tda-wasm weighted alpha API), non-negative weights.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../../third_party/geogram_delaunay/Delaunay_psm.h"

namespace tdageom {

struct RegularTriangulation3D {
  // Each tetrahedron as four indices into the input point array.
  std::vector<std::array<int, 4>> tets;
  // Per input vertex: 1 if the vertex is redundant (hidden) in the regular
  // triangulation, i.e. appears in no tetrahedron although n >= 4.
  std::vector<char> is_hidden;
};

namespace detail_rt {

// Deterministic spatial ordering of the sites (Morton / Z-order on the three
// spatial coordinates, 21 bits per axis, ties broken by input index).
//
// WHY: Geogram's own spatial sort (compute_BRIO_order) draws its randomized
// rounds from std::random_device, and its point-location walk starts from a
// tetrahedron picked with Geogram's process-global RNG, which advances between
// calls. Insertion order does not matter for input in general position — the
// regular triangulation is unique — but on cospherical input several
// triangulations are valid and the insertion order decides which one comes
// out, so two calls in the same process can differ. Supplying our own
// insertion order, disabling Geogram's reorder and resetting its RNG makes the
// result a pure function of the input.
//
// Morton order is used rather than the input order because the insertion walk
// needs spatial locality: measured on this PSM, dropping BRIO entirely costs
// 1.9x on a uniform cloud of 60k sites and 4.6x on a lexicographically
// ordered 30^3 grid, while Morton order costs 1.26x and 1.75x.
inline std::vector<int> morton_order(const std::vector<double>& lifted,
                                     std::size_t n) {
  double lo[3] = {lifted[0], lifted[1], lifted[2]};
  double hi[3] = {lifted[0], lifted[1], lifted[2]};
  for (std::size_t i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) {
      lo[d] = std::min(lo[d], lifted[4 * i + std::size_t(d)]);
      hi[d] = std::max(hi[d], lifted[4 * i + std::size_t(d)]);
    }
  }
  // Spread 21 bits so bit i lands at position 3i.
  const auto spread = [](std::uint64_t v) {
    v &= 0x1fffffull;
    v = (v | (v << 32)) & 0x1f00000000ffffull;
    v = (v | (v << 16)) & 0x1f0000ff0000ffull;
    v = (v | (v << 8)) & 0x100f00f00f00f00full;
    v = (v | (v << 4)) & 0x10c30c30c30c30c3ull;
    v = (v | (v << 2)) & 0x1249249249249249ull;
    return v;
  };
  std::vector<std::pair<std::uint64_t, int>> keys(n);
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t code = 0;
    for (int d = 0; d < 3; ++d) {
      const double span = hi[d] - lo[d];
      const double t =
          span > 0 ? (lifted[4 * i + std::size_t(d)] - lo[d]) / span : 0.0;
      code |= spread(std::uint64_t(t * 2097151.0)) << unsigned(d);
    }
    keys[i] = {code, int(i)};
  }
  std::sort(keys.begin(), keys.end());
  std::vector<int> order(n);
  for (std::size_t i = 0; i < n; ++i) order[i] = keys[i].second;
  return order;
}

// Shared body of the two 3D entry points. `require_non_negative_weights`
// keeps the historical guard on the weighted-alpha path; the order-k mosaic
// path (kfold_cover.hpp) needs the same triangulation for the non-positive
// weights of Edelsbrunner–Osang's Algorithm 1, which are mathematically just
// as valid — Geogram's BPOW lifting only needs W >= max(w).
// `deterministic_order` is described at morton_order() above.
inline RegularTriangulation3D regular_triangulation_3d_impl(
    const std::vector<double>& coords, bool require_non_negative_weights,
    bool deterministic_order) {
  if (coords.size() % 4 != 0) {
    throw std::invalid_argument(
        "regular_triangulation_3d: coords must be [x,y,z,w] per point");
  }
  const std::size_t n = coords.size() / 4;

  // Function-local static: guaranteed thread-safe one-time init. Quiet the
  // logger — a library must not write warnings to the host console.
  static const bool geo_initialized = [] {
    GEO::initialize();
    GEO::Logger::instance()->set_quiet(true);
    return true;
  }();
  (void)geo_initialized;

  RegularTriangulation3D result;
  result.is_hidden.assign(n, 0);
  if (n < 4) return result;

  // Geogram's BPOW convention: 4D embedding with 4th coordinate
  // t_i = sqrt(W - w_i), W = max weight (the triangulation is invariant
  // under a uniform weight shift).
  double max_w = coords[3];
  for (std::size_t i = 0; i < n; ++i) {
    const double w = coords[4 * i + 3];
    if (require_non_negative_weights && w < 0) {
      throw std::invalid_argument(
          "regular_triangulation_3d: weights must be non-negative");
    }
    max_w = std::max(max_w, w);
  }
  // Center the coordinates first: Geogram's lifting adds x^2+y^2+z^2 to the
  // height, so a large uniform offset would swallow small weight differences
  // in double precision. The triangulation is translation-invariant.
  double centroid[3] = {0, 0, 0};
  for (std::size_t i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) centroid[d] += coords[4 * i + d];
  }
  for (int d = 0; d < 3; ++d) centroid[d] /= double(n);

  std::vector<double> lifted(4 * n);
  for (std::size_t i = 0; i < n; ++i) {
    lifted[4 * i] = coords[4 * i] - centroid[0];
    lifted[4 * i + 1] = coords[4 * i + 1] - centroid[1];
    lifted[4 * i + 2] = coords[4 * i + 2] - centroid[2];
    lifted[4 * i + 3] = std::sqrt(max_w - coords[4 * i + 3]);
  }

  // Insertion order: ours (deterministic) or Geogram's randomized BRIO.
  std::vector<int> order;
  if (deterministic_order) {
    order = morton_order(lifted, n);
    std::vector<double> permuted(4 * n);
    for (std::size_t i = 0; i < n; ++i) {
      for (int d = 0; d < 4; ++d) {
        permuted[4 * i + std::size_t(d)] =
            lifted[4 * std::size_t(order[i]) + std::size_t(d)];
      }
    }
    lifted.swap(permuted);
    GEO::Numeric::random_reset();
  }

  GEO::Delaunay_var delaunay = GEO::Delaunay::create(4, "BPOW");
  if (deterministic_order) delaunay->set_reorder(false);
  delaunay->set_vertices(GEO::index_t(n), lifted.data());

  std::vector<char> in_a_cell(n, 0);
  const GEO::index_t nb = delaunay->nb_cells();
  result.tets.reserve(nb);
  for (GEO::index_t c = 0; c < nb; ++c) {
    std::array<int, 4> tet;
    for (GEO::index_t lv = 0; lv < 4; ++lv) {
      int v = int(delaunay->cell_vertex(c, lv));
      if (v < 0 || std::size_t(v) >= n) {
        throw std::runtime_error(
            "regular_triangulation_3d: unexpected vertex index from Geogram");
      }
      if (deterministic_order) v = order[std::size_t(v)];
      tet[lv] = v;
      in_a_cell[std::size_t(v)] = 1;
    }
    result.tets.push_back(tet);
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (!in_a_cell[i]) result.is_hidden[i] = 1;
  }
  return result;
}

}  // namespace detail_rt

// Weighted-alpha entry point. Keeps Geogram's own randomized BRIO insertion
// order: for input in general position the triangulation is unique either way,
// and the recorded alpha fixtures were taken with it. See
// regular_triangulation_3d_real_weights() for the deterministic variant and
// the Reproducibility row of WASM_HONESTY.md for what that costs on
// cospherical input.
inline RegularTriangulation3D regular_triangulation_3d(
    const std::vector<double>& coords) {
  return detail_rt::regular_triangulation_3d_impl(coords, true, false);
}

// Same triangulation, with the weight sign guard lifted. Weights may be any
// finite real; the regular triangulation is invariant under a uniform weight
// shift, so Geogram's BPOW lifting t_i = sqrt(W - w_i) with W = max(w) stays
// well defined. Used by the order-k Delaunay mosaic, whose vertex weights
// wt(v) = |loc(v)|^2 - (1/j) sum |a|^2 are non-positive by Jensen.
//
// `deterministic_order` (on by default) replaces Geogram's randomized
// insertion order with a Morton order of our own, so that the output is a pure
// function of the input even on cospherical sites — see morton_order() above.
// The order-k mosaic needs this: lattices are its flagship input, they are
// cospherical everywhere, and a fluctuating choice among valid triangulations
// would make the whole mosaic fluctuate.
inline RegularTriangulation3D regular_triangulation_3d_real_weights(
    const std::vector<double>& coords, bool deterministic_order = true) {
  return detail_rt::regular_triangulation_3d_impl(coords, false,
                                                  deterministic_order);
}

struct RegularTriangulation2D {
  // Each triangle as three indices into the input point array.
  std::vector<std::array<int, 3>> tris;
  std::vector<char> is_hidden;
};

// Weighted (regular) 2D triangulation via Geogram's "BPOW2d". Input: flat
// [u, v, w] per point. Used by the lower-dimensional alpha path after
// projecting a coplanar 3D cloud onto its affine hull.
inline RegularTriangulation2D regular_triangulation_2d(
    const std::vector<double>& coords) {
  if (coords.size() % 3 != 0) {
    throw std::invalid_argument(
        "regular_triangulation_2d: coords must be [u,v,w] per point");
  }
  const std::size_t n = coords.size() / 3;

  static const bool geo_initialized = [] {
    GEO::initialize();
    GEO::Logger::instance()->set_quiet(true);
    return true;
  }();
  (void)geo_initialized;

  RegularTriangulation2D result;
  result.is_hidden.assign(n, 0);
  if (n < 3) return result;

  double max_w = 0, centroid[2] = {0, 0};
  for (std::size_t i = 0; i < n; ++i) {
    const double w = coords[3 * i + 2];
    if (w < 0) {
      throw std::invalid_argument(
          "regular_triangulation_2d: weights must be non-negative");
    }
    max_w = std::max(max_w, w);
    centroid[0] += coords[3 * i];
    centroid[1] += coords[3 * i + 1];
  }
  centroid[0] /= double(n);
  centroid[1] /= double(n);

  std::vector<double> lifted(3 * n);
  for (std::size_t i = 0; i < n; ++i) {
    lifted[3 * i] = coords[3 * i] - centroid[0];
    lifted[3 * i + 1] = coords[3 * i + 1] - centroid[1];
    lifted[3 * i + 2] = std::sqrt(max_w - coords[3 * i + 2]);
  }

  GEO::Delaunay_var delaunay = GEO::Delaunay::create(3, "BPOW2d");
  delaunay->set_vertices(GEO::index_t(n), lifted.data());

  std::vector<char> in_a_cell(n, 0);
  const GEO::index_t nb = delaunay->nb_cells();
  result.tris.reserve(nb);
  for (GEO::index_t c = 0; c < nb; ++c) {
    std::array<int, 3> tri;
    for (GEO::index_t lv = 0; lv < 3; ++lv) {
      const int v = int(delaunay->cell_vertex(c, lv));
      if (v < 0 || std::size_t(v) >= n) {
        throw std::runtime_error(
            "regular_triangulation_2d: unexpected vertex index from Geogram");
      }
      tri[lv] = v;
      in_a_cell[std::size_t(v)] = 1;
    }
    result.tris.push_back(tri);
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (!in_a_cell[i]) result.is_hidden[i] = 1;
  }
  return result;
}

}  // namespace tdageom
