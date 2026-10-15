// Test oracle: the 3D and 2D regular triangulations through the vendored
// Geogram Delaunay PSM (third_party/geogram_delaunay, BSD-3-Clause), exactly
// as src/geom/regular_triangulation.hpp computed them until 2026-10-15, when
// the Rust triangulation (rust/tda-core/src/triangulation) replaced them.
// Kept verbatim (namespace and structs renamed) so that the native suite can
// compare the two (test_triangulation_geogram.cpp) and the benchmarks can
// time them. Not part of the module.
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

namespace geogram_oracle {

struct Tri3 {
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

// Merges sites whose rows of `lifted` (`stride` doubles per site, exactly as
// they will be handed to Geogram) are identical. Returns, per site, the
// smallest index of its class; `lifted` keeps one row per class, in index
// order, and `kept` maps each kept row back to its site.
//
// WHY: Geogram's 3D point location can run away on repeated sites
// (Delaunay3d::locate_inexact decrements its step budget past zero; measured
// natively: 2 of 24 triangulations of 200 points plus 40 copies did not
// finish in 60 s), and which copy survives follows its randomized insertion
// order. Merging first gives Geogram distinct sites and makes the surviving
// copy the first. Comparing the rows Geogram receives (after centering) also
// merges two input points that centering rounds onto one site.
inline std::vector<int> merge_repeated_sites(std::vector<double>& lifted, std::size_t n,
                                             std::size_t stride, std::vector<int>& kept) {
  std::vector<int> order(n);
  for (std::size_t i = 0; i < n; ++i) order[i] = int(i);
  const auto row = [&](int i) { return lifted.data() + std::size_t(i) * stride; };
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    const double* x = row(a);
    const double* y = row(b);
    for (std::size_t d = 0; d < stride; ++d) {
      if (x[d] != y[d]) return x[d] < y[d];
    }
    return a < b;
  });
  std::vector<int> representative(n);
  for (std::size_t k = 0; k < n; ++k) {
    const int i = order[k];
    const bool repeat = k > 0 && std::equal(row(i), row(i) + stride, row(order[k - 1]));
    representative[std::size_t(i)] = repeat ? representative[std::size_t(order[k - 1])] : i;
  }
  kept.clear();
  std::vector<double> distinct;
  distinct.reserve(lifted.size());
  for (std::size_t i = 0; i < n; ++i) {
    if (representative[i] != int(i)) continue;
    kept.push_back(int(i));
    distinct.insert(distinct.end(), row(int(i)), row(int(i)) + stride);
  }
  lifted.swap(distinct);
  return representative;
}

// Deterministic spatial order of 2D sites ([u, v, h] per site in `lifted`):
// Morton order on (u, v), 31 bits per axis, ties broken by index. The 2D
// counterpart of morton_order() above, for the same reason: Geogram's BRIO
// order and walk are randomized, and on cocircular input the triangulation
// follows them (measured natively: 6 distinct triangulations of a 9x9 grid in
// 30 calls, 27 of a 12x12 grid).
inline std::vector<int> morton_order_2d(const std::vector<double>& lifted, std::size_t n) {
  double lo[2] = {lifted[0], lifted[1]};
  double hi[2] = {lifted[0], lifted[1]};
  for (std::size_t i = 0; i < n; ++i) {
    for (int d = 0; d < 2; ++d) {
      lo[d] = std::min(lo[d], lifted[3 * i + std::size_t(d)]);
      hi[d] = std::max(hi[d], lifted[3 * i + std::size_t(d)]);
    }
  }
  // Spread 31 bits so bit i lands at position 2i.
  const auto spread = [](std::uint64_t v) {
    v &= 0x7fffffffull;
    v = (v | (v << 16)) & 0x0000ffff0000ffffull;
    v = (v | (v << 8)) & 0x00ff00ff00ff00ffull;
    v = (v | (v << 4)) & 0x0f0f0f0f0f0f0f0full;
    v = (v | (v << 2)) & 0x3333333333333333ull;
    v = (v | (v << 1)) & 0x5555555555555555ull;
    return v;
  };
  std::vector<std::pair<std::uint64_t, int>> keys(n);
  for (std::size_t i = 0; i < n; ++i) {
    std::uint64_t code = 0;
    for (int d = 0; d < 2; ++d) {
      const double span = hi[d] - lo[d];
      const double t = span > 0 ? (lifted[3 * i + std::size_t(d)] - lo[d]) / span : 0.0;
      code |= spread(std::uint64_t(t * 2147483647.0)) << unsigned(d);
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
// `merge_repeated` merges repeated sites first (merge_repeated_sites above);
// the merged ones are reported hidden.
inline Tri3 regular_triangulation_3d_impl(
    const std::vector<double>& coords, bool require_non_negative_weights,
    bool deterministic_order, bool merge_repeated = false) {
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

  Tri3 result;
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

  // Repeated sites: one row per class, `site[k]` the input index of row k.
  std::size_t sites = n;
  std::vector<int> site;
  if (merge_repeated) {
    merge_repeated_sites(lifted, n, 4, site);
    sites = site.size();
    if (sites < 4) {
      for (std::size_t i = 0; i < n; ++i) result.is_hidden[i] = 1;
      return result;
    }
  }

  // Insertion order: ours (deterministic) or Geogram's randomized BRIO.
  std::vector<int> order;
  if (deterministic_order) {
    order = morton_order(lifted, sites);
    std::vector<double> permuted(4 * sites);
    for (std::size_t i = 0; i < sites; ++i) {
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
  delaunay->set_vertices(GEO::index_t(sites), lifted.data());

  std::vector<char> in_a_cell(n, 0);
  const GEO::index_t nb = delaunay->nb_cells();
  result.tets.reserve(nb);
  for (GEO::index_t c = 0; c < nb; ++c) {
    std::array<int, 4> tet;
    for (GEO::index_t lv = 0; lv < 4; ++lv) {
      int v = int(delaunay->cell_vertex(c, lv));
      if (v < 0 || std::size_t(v) >= sites) {
        throw std::runtime_error(
            "regular_triangulation_3d: unexpected vertex index from Geogram");
      }
      if (deterministic_order) v = order[std::size_t(v)];
      if (merge_repeated) v = site[std::size_t(v)];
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
inline Tri3 regular_triangulation_3d(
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
inline Tri3 regular_triangulation_3d_real_weights(
    const std::vector<double>& coords, bool deterministic_order = true) {
  return detail_rt::regular_triangulation_3d_impl(coords, false,
                                                  deterministic_order);
}

// Unweighted Delaunay triangulation of [x, y, z, w] sites with all weights
// equal (the Delaunay–Čech builder passes w = 0), as a pure function of the
// input: Morton insertion order, Geogram's reorder off and its RNG reset (see
// morton_order), repeated sites merged onto their first copy (see
// merge_repeated_sites; the others are reported hidden).
inline Tri3 delaunay_triangulation_3d(const std::vector<double>& coords) {
  return detail_rt::regular_triangulation_3d_impl(coords, true, true, true);
}

struct Tri2 {
  // Each triangle as three indices into the input point array.
  std::vector<std::array<int, 3>> tris;
  std::vector<char> is_hidden;
};

// Weighted (regular) 2D triangulation via Geogram's "BPOW2d". Input: flat
// [u, v, w] per point. Used by the lower-dimensional alpha path after
// projecting a coplanar 3D cloud onto its affine hull (with Geogram's own,
// randomized order), and by the Delaunay–Čech builder on 2D and coplanar
// input with `deterministic_order` (Morton order, reorder off, RNG reset; see
// morton_order_2d) and `merge_repeated` (see merge_repeated_sites; the merged
// sites are reported hidden).
inline Tri2 regular_triangulation_2d(
    const std::vector<double>& coords, bool deterministic_order = false,
    bool merge_repeated = false) {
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

  Tri2 result;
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

  std::size_t sites = n;
  std::vector<int> site;
  if (merge_repeated) {
    detail_rt::merge_repeated_sites(lifted, n, 3, site);
    sites = site.size();
    if (sites < 3) {
      for (std::size_t i = 0; i < n; ++i) result.is_hidden[i] = 1;
      return result;
    }
  }
  std::vector<int> order;
  if (deterministic_order) {
    order = detail_rt::morton_order_2d(lifted, sites);
    std::vector<double> permuted(3 * sites);
    for (std::size_t i = 0; i < sites; ++i) {
      for (int d = 0; d < 3; ++d) {
        permuted[3 * i + std::size_t(d)] = lifted[3 * std::size_t(order[i]) + std::size_t(d)];
      }
    }
    lifted.swap(permuted);
    GEO::Numeric::random_reset();
  }

  GEO::Delaunay_var delaunay = GEO::Delaunay::create(3, "BPOW2d");
  if (deterministic_order) delaunay->set_reorder(false);
  delaunay->set_vertices(GEO::index_t(sites), lifted.data());

  std::vector<char> in_a_cell(n, 0);
  const GEO::index_t nb = delaunay->nb_cells();
  result.tris.reserve(nb);
  for (GEO::index_t c = 0; c < nb; ++c) {
    std::array<int, 3> tri;
    for (GEO::index_t lv = 0; lv < 3; ++lv) {
      int v = int(delaunay->cell_vertex(c, lv));
      if (v < 0 || std::size_t(v) >= sites) {
        throw std::runtime_error(
            "regular_triangulation_2d: unexpected vertex index from Geogram");
      }
      if (deterministic_order) v = order[std::size_t(v)];
      if (merge_repeated) v = site[std::size_t(v)];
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


// The k-fold cover's exact signs as they were computed with Geogram's
// expansion arithmetic until 2026-10-15 (src/geom/kfold_cover.hpp then;
// dot_diff_sign here without its double-precision first stage, so the exact
// sign is compared), and Geogram's predicates it called.
inline void ensure_initialized() {
  static const bool initialized = [] {
    GEO::initialize();
    GEO::Logger::instance()->set_quiet(true);
    return true;
  }();
  (void)initialized;
}

// NOTE: this is deliberately NOT GEO::PCK::dot_3d. In the vendored Geogram
// PSM that entry point filters with det_3d_filter(), which evaluates the 3x3
// determinant |p0 p1 p2| rather than the dot product of differences, so it
// returns the wrong sign whenever the filter succeeds (verified against a
// direct evaluation; only its exact fallback dot_3d_exact() is correct).
inline GEO::Sign dot_diff_sign_exact(const double* a, const double* b,
                               const double* c) {
  using GEO::expansion_nt;
  expansion_nt total(0.0);
  for (int d = 0; d < 3; ++d) {
    total = total + expansion_nt(expansion_nt::DIFF, b[d], a[d]) *
                        expansion_nt(expansion_nt::DIFF, c[d], a[d]);
  }
  return total.sign();
}

// Same expression evaluated with Geogram's arbitrary-precision expansions.
inline GEO::Sign circumcentre_side_sign_exact(const double* q0, const double* q1,
                                              const double* q2,
                                              const double* q3) {
  using GEO::expansion_nt;
  const double* q[3] = {q1, q2, q3};
  expansion_nt u[3][3];
  for (int i = 0; i < 3; ++i) {
    for (int d = 0; d < 3; ++d) {
      u[i][d] = expansion_nt(expansion_nt::DIFF, q[i][d], q0[d]);
    }
  }
  const auto ex_cross = [](const expansion_nt* a, const expansion_nt* b,
                           expansion_nt* out) {
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
  };
  const auto ex_dot = [](const expansion_nt* a, const expansion_nt* b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  };
  expansion_nt w[3][3];
  ex_cross(u[1], u[2], w[0]);
  ex_cross(u[2], u[0], w[1]);
  ex_cross(u[0], u[1], w[2]);
  expansion_nt n[3];
  for (int d = 0; d < 3; ++d) n[d] = w[0][d] + w[1][d] + w[2][d];
  expansion_nt det = ex_dot(u[0], w[0]);
  expansion_nt total = det * det * 2.0;
  for (int i = 0; i < 3; ++i) {
    total = total - ex_dot(u[i], u[i]) * ex_dot(w[i], n);
  }
  return total.sign();
}

}  // namespace geogram_oracle
