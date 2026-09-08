// Pins the GUDHI-side contract that the cubical bindings in
// src/persistent_cohomology.cpp depend on: in
// Gudhi::cubical_complex::Bitmap_cubical_complex_base, **sizes[0] is the
// fastest-varying axis** of the flat top-dimensional-cell array.
//
// Citations, in the vendored/installed GUDHI headers:
//   * gudhi/Bitmap_cubical_complex_base.h:564-576 — `set_up_containers` walks
//     `sizes` front to back with `multiplier` starting at 1, so
//     `multipliers[0] == 1` and axis 0 has unit stride.
//   * gudhi/Bitmap_cubical_complex_base.h:325-338 —
//     `Top_dimensional_cells_iterator::operator++` increments `counter[0]`
//     first; `setup_bitmap_based_on_top_dimensional_cells_list` (lines 661-686)
//     fills the bitmap by walking that iterator over the caller's array in
//     order.
//
// A row-major image (x fastest, which is the layout every caller of this
// library passes) therefore needs {width, height}, and a row-major volume
// needs {width, height, depth}. The bindings used to pass {height, width} and
// {depth, height, width}. That is NOT a transpose: it reads the flat array
// with the wrong stride, and scrambles the picture whenever width != height.
//
// The persistence checks below compare GUDHI against an independent F2
// boundary-matrix reduction written from the definition of the
// T-construction, in this file. It shares no code with GUDHI or with src/.

#include "tdd.hpp"

#include <gudhi/Bitmap_cubical_complex.h>
#include <gudhi/Bitmap_cubical_complex_base.h>
#include <gudhi/Persistent_cohomology.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <array>
#include <iterator>
#include <set>
#include <tuple>
#include <vector>

namespace {

using Cubical_complex = Gudhi::cubical_complex::Bitmap_cubical_complex<
    Gudhi::cubical_complex::Bitmap_cubical_complex_base<double>>;
using Cubical_persistence = Gudhi::persistent_cohomology::Persistent_cohomology<
    Cubical_complex, Gudhi::persistent_cohomology::Field_Zp>;

constexpr double kInf = std::numeric_limits<double>::infinity();

struct Interval {
  int dimension;
  double birth;
  double death;
  bool operator<(const Interval& o) const {
    return std::tie(dimension, birth, death) < std::tie(o.dimension, o.birth, o.death);
  }
  bool operator==(const Interval& o) const {
    return dimension == o.dimension && birth == o.birth && death == o.death;
  }
};

// --- the engine's path: GUDHI, with sizes[0] the fastest-varying axis -------

std::vector<Interval> gudhi_diagram(const std::vector<unsigned>& sizes,
                                    const std::vector<double>& values) {
  Cubical_complex complex(sizes, values);
  Cubical_persistence ph(complex);
  ph.init_coefficients(2);
  ph.compute_persistent_cohomology();

  std::vector<Interval> out;
  for (int d = 0; d <= static_cast<int>(sizes.size()); ++d) {
    for (const auto& iv : ph.intervals_in_dimension(d)) {
      out.push_back({d, iv.first, iv.second});
    }
  }
  std::sort(out.begin(), out.end());
  return out;
}

// --- the oracle: T-construction + textbook F2 reduction, written here ------

// A cell is a coordinate vector c with c[i] in [0, 2 * n_i]; c[i] odd means the
// cell spans axis i, and the number of odd coordinates is its dimension. Top
// cells (all coordinates odd) carry the input values; every other cell enters
// at the minimum over the top cells containing it.
std::vector<Interval> oracle_diagram(const std::vector<unsigned>& shape,
                                     const std::vector<double>& values) {
  const std::size_t d = shape.size();

  std::vector<std::size_t> bdim(d), mult(d), tmult(d);
  std::size_t total = 1, tprod = 1;
  for (std::size_t i = 0; i < d; ++i) {
    bdim[i] = 2 * static_cast<std::size_t>(shape[i]) + 1;
    mult[i] = total;
    total *= bdim[i];
    tmult[i] = tprod;
    tprod *= shape[i];
  }

  auto coords_of = [&](std::size_t idx) {
    std::vector<std::size_t> c(d);
    for (std::size_t i = 0; i < d; ++i) { c[i] = idx % bdim[i]; idx /= bdim[i]; }
    return c;
  };
  auto index_of = [&](const std::vector<std::size_t>& c) {
    std::size_t s = 0;
    for (std::size_t i = 0; i < d; ++i) s += c[i] * mult[i];
    return s;
  };

  std::vector<double> fil(total, kInf);
  std::vector<int> dim(total, 0);
  for (std::size_t idx = 0; idx < total; ++idx) {
    const auto c = coords_of(idx);
    std::vector<std::size_t> even;
    int cell_dim = 0;
    for (std::size_t i = 0; i < d; ++i) {
      if (c[i] % 2 == 1) ++cell_dim; else even.push_back(i);
    }
    dim[idx] = cell_dim;

    double best = kInf;
    const std::size_t k = even.size();
    for (std::size_t mask = 0; mask < (std::size_t(1) << k); ++mask) {
      std::vector<std::size_t> t = c;
      bool ok = true;
      for (std::size_t j = 0; j < k; ++j) {
        const std::size_t i = even[j];
        if ((mask >> j) & 1u) {
          t[i] = c[i] + 1;
        } else {
          if (c[i] == 0) { ok = false; break; }
          t[i] = c[i] - 1;
        }
        if (t[i] > 2u * shape[i] - 1u) { ok = false; break; }
      }
      if (!ok) continue;
      std::size_t vi = 0;
      for (std::size_t i = 0; i < d; ++i) vi += ((t[i] - 1) / 2) * tmult[i];
      best = std::min(best, values[vi]);
    }
    fil[idx] = best;
  }

  std::vector<std::size_t> order(total);
  std::iota(order.begin(), order.end(), std::size_t(0));
  std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
    if (fil[a] != fil[b]) return fil[a] < fil[b];
    if (dim[a] != dim[b]) return dim[a] < dim[b];
    return a < b;
  });
  std::vector<std::size_t> rank(total);
  for (std::size_t r = 0; r < total; ++r) rank[order[r]] = r;

  auto boundary_of = [&](std::size_t idx) {
    const auto c = coords_of(idx);
    std::vector<std::size_t> out;
    for (std::size_t i = 0; i < d; ++i) {
      if (c[i] % 2 == 0) continue;
      for (int delta : {-1, 1}) {
        auto f = c;
        f[i] = static_cast<std::size_t>(static_cast<long long>(c[i]) + delta);
        out.push_back(rank[index_of(f)]);
      }
    }
    std::sort(out.begin(), out.end());
    return out;
  };

  auto symdiff = [](const std::vector<std::size_t>& a,
                    const std::vector<std::size_t>& b) {
    std::vector<std::size_t> out;
    std::set_symmetric_difference(a.begin(), a.end(), b.begin(), b.end(),
                                  std::back_inserter(out));
    return out;
  };

  std::vector<std::vector<std::size_t>> reduced(total);
  std::vector<std::size_t> low_to_col(total, total);  // total == "none"
  std::vector<bool> paired(total, false);
  std::vector<Interval> out;

  for (std::size_t j = 0; j < total; ++j) {
    auto col = boundary_of(order[j]);
    while (!col.empty() && low_to_col[col.back()] != total) {
      col = symdiff(col, reduced[low_to_col[col.back()]]);
    }
    if (!col.empty()) {
      const std::size_t low = col.back();
      low_to_col[low] = j;
      reduced[j] = col;
      paired[low] = true;
      paired[j] = true;
      const double birth = fil[order[low]];
      const double death = fil[order[j]];
      // GUDHI's length_interval policy keeps only death - birth > 0.
      if (death > birth) out.push_back({dim[order[low]], birth, death});
    }
  }
  for (std::size_t j = 0; j < total; ++j) {
    if (!paired[j]) out.push_back({dim[order[j]], fil[order[j]], kInf});
  }

  std::sort(out.begin(), out.end());
  return out;
}

// --- fixtures --------------------------------------------------------------

std::vector<double> seeded(std::size_t n, std::uint32_t seed) {
  std::vector<double> out(n);
  std::uint32_t s = seed;
  for (std::size_t i = 0; i < n; ++i) {
    s = s * 1664525u + 1013904223u;
    out[i] = static_cast<double>((s >> 16) % 17u);
  }
  return out;
}

// 11 wide x 9 tall "theta": the 0-valued pixels form a closed ring
// (x in 1..9, y in 1..7) with a vertical bar at x = 5; the two 3x5 chambers it
// encloses, and the outer margin, are 1.
//   sublevel 0: one connected ring-with-bar, two bounded chambers -> b0=1, b1=2
//   sublevel 1: the full 11x9 rectangle                           -> b0=1, b1=0
// so the diagram is exactly H0 (0, inf) and H1 (0, 1) twice.
std::vector<double> theta_image() {
  std::vector<double> v(11 * 9, 1.0);
  auto set = [&](int x, int y) { v[static_cast<std::size_t>(x + y * 11)] = 0.0; };
  for (int x = 1; x <= 9; ++x) { set(x, 1); set(x, 7); }
  for (int y = 1; y <= 7; ++y) { set(1, y); set(5, y); set(9, y); }
  return v;
}

std::vector<double> transpose2d(const std::vector<double>& v, unsigned w, unsigned h) {
  std::vector<double> out(v.size());
  for (unsigned y = 0; y < h; ++y)
    for (unsigned x = 0; x < w; ++x) out[y + x * h] = v[x + y * w];
  return out;
}

}  // namespace

// ===========================================================================

TEST(gudhi_bitmap_sizes_zero_is_the_fastest_varying_axis) {
  // sizes {3, 2} over values 0..5. If sizes[0] has unit stride the picture is
  //   0 1 2
  //   3 4 5
  // so 2 and 3 are NOT neighbours, while 0-1, 1-2, 3-4, 4-5, 0-3, 1-4, 2-5 are.
  // Under the opposite convention the picture would be 3 tall and 2 wide and
  // 2-3 would share an edge.
  Cubical_complex complex(std::vector<unsigned>{3, 2},
                          std::vector<double>{0, 1, 2, 3, 4, 5});

  // Recover each top cell in the order GUDHI filled it from the input array.
  std::vector<std::size_t> top_cells;
  for (auto it = complex.top_dimensional_cells_iterator_begin();
       it != complex.top_dimensional_cells_iterator_end(); ++it) {
    top_cells.push_back(*it);
  }
  CHECK(top_cells.size() == 6);

  // Value i landed on top cell i: the fill order IS the caller's array order.
  for (std::size_t i = 0; i < top_cells.size(); ++i) {
    CHECK(complex.filtration(top_cells[i]) == static_cast<double>(i));
  }

  auto share_a_face = [&](std::size_t a, std::size_t b) {
    std::set<std::size_t> fa;
    for (auto f : complex.boundary_simplex_range(a)) fa.insert(f);
    for (auto f : complex.boundary_simplex_range(b)) {
      if (fa.count(f)) return true;
    }
    return false;
  };

  CHECK(share_a_face(top_cells[0], top_cells[1]));  // x neighbours
  CHECK(share_a_face(top_cells[1], top_cells[2]));
  CHECK(share_a_face(top_cells[3], top_cells[4]));
  CHECK(share_a_face(top_cells[4], top_cells[5]));
  CHECK(share_a_face(top_cells[0], top_cells[3]));  // y neighbours (stride 3)
  CHECK(share_a_face(top_cells[1], top_cells[4]));
  CHECK(share_a_face(top_cells[2], top_cells[5]));
  CHECK(!share_a_face(top_cells[2], top_cells[3]));  // wraps a row: not adjacent
  CHECK(!share_a_face(top_cells[0], top_cells[4]));  // diagonal
}

TEST(t_construction_11x9_theta_matches_the_hand_computation) {
  const auto image = theta_image();
  const std::vector<Interval> expected = {
      {0, 0.0, kInf}, {1, 0.0, 1.0}, {1, 0.0, 1.0}};

  // The oracle reproduces the hand-computed answer...
  CHECK(oracle_diagram({11, 9}, image) == expected);
  // ...and so does GUDHI, given the row-major axis order {width, height}.
  CHECK(gudhi_diagram({11, 9}, image) == expected);

  // The reversed order the bindings used to pass is not a transpose: it reads
  // the flat array with stride 9 and scrambles the picture. Recorded here so
  // the difference is visible, not just asserted away: nine H0 classes and no
  // loop, against one component and two loops.
  const auto wrong = gudhi_diagram({9, 11}, image);
  CHECK(wrong.size() == 9);
  CHECK(std::none_of(wrong.begin(), wrong.end(),
                     [](const Interval& i) { return i.dimension == 1; }));
  CHECK(!(wrong == expected));
}

TEST(t_construction_diagram_is_invariant_under_transposing_the_image) {
  const auto image = theta_image();
  const auto flipped = transpose2d(image, 11, 9);
  // Transposing a grid is a cellular isomorphism, so the diagram cannot move.
  CHECK(gudhi_diagram({11, 9}, image) == gudhi_diagram({9, 11}, flipped));
}

TEST(t_construction_matches_the_independent_f2_oracle_on_non_square_grids) {
  const std::vector<std::pair<unsigned, unsigned>> shapes = {
      {11, 9}, {9, 11}, {4, 7}, {7, 4}, {6, 6}};
  std::uint32_t seed = 1;
  for (const auto& [w, h] : shapes) {
    const auto image = seeded(static_cast<std::size_t>(w) * h, seed++);
    CHECK(gudhi_diagram({w, h}, image) == oracle_diagram({w, h}, image));
    const auto flipped = transpose2d(image, w, h);
    CHECK(gudhi_diagram({h, w}, flipped) == oracle_diagram({w, h}, image));
  }
}

TEST(t_construction_matches_the_independent_f2_oracle_on_3d_boxes) {
  const std::vector<std::array<unsigned, 3>> boxes = {
      {3, 4, 5}, {5, 4, 3}, {2, 3, 4}};
  for (const auto& b : boxes) {
    const std::vector<unsigned> shape = {b[0], b[1], b[2]};
    const auto volume =
        seeded(static_cast<std::size_t>(b[0]) * b[1] * b[2], b[0] * 100 + b[1] * 10 + b[2]);
    CHECK(gudhi_diagram(shape, volume) == oracle_diagram(shape, volume));
  }
}

TEST(t_construction_3x4x5_tunnel_matches_the_hand_computation) {
  // 3 wide x 4 tall x 5 deep, row-major. Everything is 1 except a straight
  // 1x1x5 bar of 0 along z at (x=1, y=1). The bar is contractible, so
  //   sublevel 0: b0 = 1, b1 = 0, b2 = 0
  //   sublevel 1: the full box, still one component
  // and the diagram is just H0 (0, inf).
  const unsigned W = 3, H = 4, D = 5;
  std::vector<double> volume(static_cast<std::size_t>(W) * H * D, 1.0);
  for (unsigned z = 0; z < D; ++z) volume[1 + 1 * W + z * W * H] = 0.0;

  const std::vector<Interval> expected = {{0, 0.0, kInf}};
  CHECK(oracle_diagram({W, H, D}, volume) == expected);
  CHECK(gudhi_diagram({W, H, D}, volume) == expected);
}
