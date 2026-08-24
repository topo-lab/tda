// Weighted (regular) 3D triangulation via the vendored Geogram Delaunay PSM
// (third_party/geogram_delaunay, BSD-3-Clause). Replaces CGAL's GPL-3
// Regular_triangulation for the weighted alpha complex path.
//
// Input: flat [x, y, z, w] per point (same convention as the existing
// tda-wasm weighted alpha API), non-negative weights.
#pragma once

#include <array>
#include <cmath>
#include <stdexcept>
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

inline RegularTriangulation3D regular_triangulation_3d(
    const std::vector<double>& coords) {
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
  double max_w = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const double w = coords[4 * i + 3];
    if (w < 0) {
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

  GEO::Delaunay_var delaunay = GEO::Delaunay::create(4, "BPOW");
  delaunay->set_vertices(GEO::index_t(n), lifted.data());

  std::vector<char> in_a_cell(n, 0);
  const GEO::index_t nb = delaunay->nb_cells();
  result.tets.reserve(nb);
  for (GEO::index_t c = 0; c < nb; ++c) {
    std::array<int, 4> tet;
    for (GEO::index_t lv = 0; lv < 4; ++lv) {
      const int v = int(delaunay->cell_vertex(c, lv));
      if (v < 0 || std::size_t(v) >= n) {
        throw std::runtime_error(
            "regular_triangulation_3d: unexpected vertex index from Geogram");
      }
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

}  // namespace tdageom
