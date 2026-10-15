// Regular (weighted Delaunay) triangulations for the weighted alpha,
// Delaunay–Čech and k-fold cover builders.
//
// 3D: the Rust triangulation of rust/tda-core/src/triangulation (exact
// predicates, Simulation of Simplicity), called through the C ABI of
// rust/tda-core-c (src/triangulation.rs), which the module links. It replaced
// the vendored Geogram Delaunay PSM's "BPOW" on 2026-10-15 with the same
// output: the wrapper steps (centring, Geogram's BPOW lifting, merging,
// Morton order) moved into Rust operation for operation, and the tie rule is
// Geogram's. The Geogram path lives on as a test oracle in
// test/native/geogram_oracle.hpp.
//
// 2D: Geogram's "BPOW2d" (third_party/geogram_delaunay, BSD-3-Clause).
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

#include "../../third_party/geogram_delaunay/Delaunay_psm.h"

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

// Flags of tda_regular_triangulation_3d (rust/tda-core-c/src/triangulation.rs).
constexpr std::uint32_t kNonNegativeWeights = 1;
constexpr std::uint32_t kDeterministicOrder = 2;

// Merges sites whose rows of `lifted` (`stride` doubles per site, exactly as
// they will be handed to Geogram) are identical. Returns, per site, the
// smallest index of its class; `lifted` keeps one row per class, in index
// order, and `kept` maps each kept row back to its site. Used by the 2D path
// (the 3D one does the same in Rust).
//
// WHY: which copy survives followed Geogram's randomized insertion order, and
// its 3D point location could run away on repeated sites. Merging first gives
// Geogram distinct sites and makes the surviving copy the first. Comparing
// the rows Geogram receives (after centering) also merges two input points
// that centering rounds onto one site.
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
// Morton order on (u, v), 31 bits per axis, ties broken by index. Geogram's
// BRIO order and walk are randomized, and on cocircular input the
// triangulation follows them (measured natively: 6 distinct triangulations of
// a 9x9 grid in 30 calls, 27 of a 12x12 grid).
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
  const std::size_t n = coords.size() / 4;
  std::vector<std::uint8_t> hidden(n, 0);
  const std::uint32_t flags = (require_non_negative_weights ? kNonNegativeWeights : 0) |
                              (deterministic_order ? kDeterministicOrder : 0);
  TdaCells r = tda_regular_triangulation_3d(coords.data(), coords.size(), flags, hidden.data());
  if (r.status != 0) {
    const std::string message(r.error, r.error_len);
    const std::uint32_t status = r.status;
    tda_cells_free(&r);
    if (status == 1) throw std::invalid_argument(message);
    throw std::length_error(message);
  }
  RegularTriangulation3D result;
  result.tets.reserve(r.len / 4);
  for (std::size_t t = 0; t + 4 <= r.len; t += 4) {
    result.tets.push_back({int(r.cells[t]), int(r.cells[t + 1]), int(r.cells[t + 2]),
                           int(r.cells[t + 3])});
  }
  tda_cells_free(&r);
  result.is_hidden.assign(hidden.begin(), hidden.end());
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
// wt(v) = |loc(v)|^2 - (1/j) sum |a|^2 are non-positive by Jensen.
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

// Weighted (regular) 2D triangulation via Geogram's "BPOW2d". Input: flat
// [u, v, w] per point. Used by the lower-dimensional alpha path after
// projecting a coplanar 3D cloud onto its affine hull (with Geogram's own,
// randomized order), and by the Delaunay–Čech builder on 2D and coplanar
// input with `deterministic_order` (Morton order, reorder off, RNG reset; see
// morton_order_2d) and `merge_repeated` (see merge_repeated_sites; the merged
// sites are reported hidden).
inline RegularTriangulation2D regular_triangulation_2d(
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

}  // namespace tdageom
