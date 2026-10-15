// The C++ representation engines the module ran until 2026-10-15, kept as
// the oracles of their Rust port (rust/tda-core/src/representations).
//
// A NATIVE-TEST ORACLE, NOT PART OF THE MODULE (since 2026-10-15): nothing in
// src/ includes it. It holds, unchanged, the landscape kernel that was
// src/geom/landscape.hpp (below) and, at the end, the loop of the image entry
// point persistenceImageFlat of src/persistent_cohomology.cpp, taken out of
// its Emscripten wrapper. test_landscape.cpp pins the first against the
// definition; benchmarks/rust_representations/differential.cpp holds the
// Rust port to both, bit for bit.
//
// Persistence landscapes sampled on a grid, written from the definition
// (Bubenik, "Statistical topological data analysis using persistence
// landscapes", JMLR 16, 2015):
//
//   lambda_k(t) = the k-th largest of max(0, min(t - b, d - t))
//
// over the finite pairs (b, d) of a diagram, counted with multiplicity, and 0
// when fewer than k pairs hold t strictly inside (b, d).
//
// Every value is one tent evaluated as min(t - b, d - t) in double precision,
// so the result is bit for bit the one of evaluating the definition point by
// point. (The point-by-point loop this replaces, in
// src/persistent_cohomology.cpp until 2026-10-05, also took (d - b) / 2 into
// the minimum. Rounding is monotone and halving is exact, so
// min(fl(t - b), fl(d - t)) = fl(min(t - b, d - t)) <= fl((d - b) / 2): that
// term never decided a value.) Only the order of the work differs:
//
//   - the grid is sorted once (a permutation, only when it is not already in
//     ascending order), so each pair's tent covers one contiguous run of grid
//     points, found by two binary searches;
//   - levels 1 to kLandscapeTopK walk each pair's run and keep the k largest
//     tents of every grid point in a small descending buffer (levels 1 and 2
//     in plain arrays): O(n log g + s k) time for n pairs, g grid points and
//     s (pair, grid point) incidences, O(g k) memory;
//   - higher levels sweep the grid once, keeping the pairs whose run holds the
//     current point (entered by bucket, left lazily), and select the k-th
//     largest of their tents (std::nth_element): O(n log g + s) expected time,
//     O(n + g) memory, whatever k is.
//
// The point-by-point loop was O(g (n + m log m)) with m tents at a point, and
// allocated at every point. GUDHI's representations.Landscape fills a dense
// g x n matrix of tents and partitions every row (O(g n)); persim's
// PersLandscapeApprox walks each pair's run like here, in Python, after
// snapping the pairs to the grid. Neither was used as code here.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <numeric>
#include <vector>

namespace tdageom {

/// Highest level served by the per-point top-k buffers; above it, the sweep.
constexpr std::size_t kLandscapeTopK = 16;

/// The level-th landscape at every point of `xs` (ascending, g points), into
/// `out` (zeros on entry). `bd` holds n pairs as [b, d] * n, every one finite
/// with b < d; 1 <= level <= n.
inline void landscape_sorted(const double* bd, std::size_t n, std::size_t level, const double* xs, std::size_t g,
                             double* out) {
  if (level <= kLandscapeTopK) {
    // top[i * level ...]: the `level` largest tents at point i, descending;
    // zeros until filled (a tent is positive, so it always beats an empty slot).
    // Level 1 keeps its maximum in `out` itself, level 2 its second in `out`.
    std::vector<double> top(level == 1 ? 0 : (level == 2 ? g : g * level), 0.0);
    for (std::size_t j = 0; j < n; ++j) {
      const double b = bd[2 * j];
      const double d = bd[2 * j + 1];
      const std::size_t hi = static_cast<std::size_t>(std::lower_bound(xs, xs + g, d) - xs);
      std::size_t i = static_cast<std::size_t>(std::upper_bound(xs, xs + hi, b) - xs);
      if (level == 1) {
        for (; i < hi; ++i) {
          const double x = xs[i];
          const double u = x - b;
          const double w = d - x;
          const double v = u < w ? u : w;
          if (v > out[i]) out[i] = v;
        }
      } else if (level == 2) {
        double* first = top.data();
        for (; i < hi; ++i) {
          const double x = xs[i];
          const double u = x - b;
          const double w = d - x;
          const double v = u < w ? u : w;
          if (v > out[i]) {
            if (v > first[i]) {
              out[i] = first[i];
              first[i] = v;
            } else {
              out[i] = v;
            }
          }
        }
      } else {
        for (; i < hi; ++i) {
          const double x = xs[i];
          const double u = x - b;
          const double w = d - x;
          const double v = u < w ? u : w;
          double* buf = top.data() + i * level;
          std::size_t p = level - 1;
          if (!(v > buf[p])) continue;
          while (p > 0 && buf[p - 1] < v) {
            buf[p] = buf[p - 1];
            --p;
          }
          buf[p] = v;
        }
      }
    }
    if (level > 2) {
      for (std::size_t i = 0; i < g; ++i) out[i] = top[i * level + level - 1];
    }
    return;
  }
  // Higher levels: one sweep over the grid. A pair enters at the first point
  // above its birth (bucketed by that index) and leaves, lazily, at the first
  // point at or above its death.
  std::vector<std::uint32_t> enter(g + 1, 0);
  std::vector<std::int64_t> start(n, -1);
  std::size_t live = 0;
  for (std::size_t j = 0; j < n; ++j) {
    const std::size_t s = static_cast<std::size_t>(std::upper_bound(xs, xs + g, bd[2 * j]) - xs);
    if (s >= g || !(xs[s] < bd[2 * j + 1])) continue;
    start[j] = static_cast<std::int64_t>(s);
    ++enter[s + 1];
    ++live;
  }
  if (live < level) return;
  for (std::size_t i = 0; i < g; ++i) enter[i + 1] += enter[i];
  std::vector<std::uint32_t> order(live);
  {
    std::vector<std::uint32_t> fill(enter.begin(), enter.end() - 1);
    for (std::size_t j = 0; j < n; ++j) {
      if (start[j] >= 0) order[fill[static_cast<std::size_t>(start[j])]++] = static_cast<std::uint32_t>(j);
    }
  }
  std::vector<double> ab(live), ad(live), tents(live);
  std::size_t m = 0;
  std::size_t next = 0;
  for (std::size_t i = 0; i < g; ++i) {
    const double x = xs[i];
    for (const std::size_t end = enter[i + 1]; next < end; ++next) {
      const std::uint32_t j = order[next];
      ab[m] = bd[2 * j];
      ad[m] = bd[2 * j + 1];
      ++m;
    }
    std::size_t c = 0;
    for (std::size_t a = 0; a < m;) {
      const double d = ad[a];
      if (d <= x) {  // left for good: the grid only goes up
        --m;
        ab[a] = ab[m];
        ad[a] = ad[m];
        continue;  // look at the pair moved into the hole
      }
      const double u = x - ab[a];
      const double w = d - x;
      tents[c++] = u < w ? u : w;
      ++a;
    }
    if (c >= level) {
      std::nth_element(tents.begin(), tents.begin() + static_cast<std::ptrdiff_t>(level - 1),
                       tents.begin() + static_cast<std::ptrdiff_t>(c), std::greater<double>());
      out[i] = tents[level - 1];
    }
  }
}

/// The level-th landscape of n pairs `bd` ([b, d] * n, finite, b < d) at the
/// g points `points` (finite, any order, repeats allowed), in their order.
/// Level 0 or a level above n gives zeros.
inline std::vector<double> persistence_landscape(const double* bd, std::size_t n, std::size_t level,
                                                 const double* points, std::size_t g) {
  std::vector<double> out(g, 0.0);
  if (g == 0 || level == 0 || level > n) return out;
  if (std::is_sorted(points, points + g)) {
    landscape_sorted(bd, n, level, points, g, out.data());
    return out;
  }
  std::vector<std::uint32_t> order(g);
  std::iota(order.begin(), order.end(), 0u);
  std::sort(order.begin(), order.end(), [points](std::uint32_t p, std::uint32_t q) { return points[p] < points[q]; });
  std::vector<double> xs(g), sorted_out(g, 0.0);
  for (std::size_t i = 0; i < g; ++i) xs[i] = points[order[i]];
  landscape_sorted(bd, n, level, xs.data(), g, sorted_out.data());
  for (std::size_t i = 0; i < g; ++i) out[order[i]] = sorted_out[i];
  return out;
}

}  // namespace tdageom

namespace tdageom {

/// The persistence image of persistenceImageFlat (src/persistent_cohomology.cpp
/// at 0657e6e6), its loop unchanged: every finite pair of `bd` ([birth, death]
/// * n, in the input order) with death > birth adds (death - birth)^weight_power
/// times a Gaussian of standard deviation sigma centred at (birth, death -
/// birth), evaluated at the pixel centres of a rows x cols grid over
/// [birth_min, birth_max] x [pers_min, pers_max]; row-major, row 0 the lowest
/// persistence. The entry point refused rows or cols <= 0 and an odd length.
inline std::vector<double> persistence_image(const std::vector<double>& bd, int rows, int cols, double birth_min,
                                             double birth_max, double pers_min, double pers_max, double sigma,
                                             double weight_power) {
  const double dx = (birth_max - birth_min) / cols;
  const double dy = (pers_max - pers_min) / rows;
  std::vector<double> image(std::size_t(rows) * std::size_t(cols), 0.0);
  const double gaussian_factor = 1.0 / (2.0 * sigma * sigma);
  for (std::size_t k = 0; k + 1 < bd.size(); k += 2) {
    const double birth = bd[k];
    const double death = bd[k + 1];
    if (std::isinf(death)) continue;
    const double persistence = death - birth;
    if (persistence <= 0.0) continue;
    const double weight = std::pow(persistence, weight_power);
    for (int iy = 0; iy < rows; ++iy) {
      const double pixel_y = pers_min + (iy + 0.5) * dy;
      for (int ix = 0; ix < cols; ++ix) {
        const double pixel_x = birth_min + (ix + 0.5) * dx;
        const double dist_x = pixel_x - birth;
        const double dist_y = pixel_y - persistence;
        image[std::size_t(iy) * std::size_t(cols) + std::size_t(ix)] +=
            weight * std::exp(-(dist_x * dist_x + dist_y * dist_y) * gaussian_factor);
      }
    }
  }
  return image;
}

}  // namespace tdageom
