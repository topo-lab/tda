// The Rust geometry (rust/tda-core/src/geometry, through the C ABI of
// rust/tda-core-c/src/geometry.rs) against the C++ it replaced on
// 2026-10-15, kept here as the oracle (spheres_nd.hpp, cech_complex.hpp,
// spheres.hpp, kdtree.hpp, sampling.hpp, witness_complex.hpp), compiled as
// this suite compiles everything (-ffp-contract=off: the arithmetic of the
// WebAssembly build). Every comparison is on the bits:
//
//   A  smallest enclosing ball, dimensions 1 to 12, ten kinds of point sets
//      (uniform, lattice, flat, far from the origin, tiny, repeated, hypercube
//      vertices, collinear, on a sphere up to rounding, near overflow), against
//      min_enclosing_ball_nd and, in dimensions 1 to 3, min_enclosing_ball_small;
//      the Rust stack form and vector form against each other
//   B  ball_of_support on degenerate supports (repeated, collinear, coplanar,
//      nearly collinear)
//   C  whole Čech complexes in emission order (seeded, symmetric, repeated,
//      collinear, lattice, all equal, overflowing, budget, refusals)
//   D  the value rule directly (simplex_ball), with facet balls several
//      facets satisfy, so the facet order of rule (1) decides: whole
//      complexes cannot see it since the monotone raise (report 02, §1.2)
//   E  power sphere of 1 to 4 weighted points, generic, degenerate, nearly
//      dependent and near overflow
//   F  farthest-point sampling (ties to the smallest index)
//   G  kd-tree k nearest and range against the C++ tree: grids with ties,
//      where the far side must be explored on equality
//   H  whole witness complexes in the builder's order (the 20 CGAL-recorded
//      cases of witness_fixture.hpp, seeded clouds, the kd-tree path),
//      refusals by message
//   I  the Delaunay–Čech values (now Rust) against the oracle's value rule
//      applied to the same triangulation
//
// The sizes scale with TDA_DIFF_SCALE (default 1, a few seconds under the
// sanitizers; the report's large run used 20).
#include "tdd.hpp"

#include "../../src/geom/delaunay_cech.hpp"
#include "cech_complex.hpp"
#include "kdtree.hpp"
#include "sampling.hpp"
#include "spheres.hpp"
#include "spheres_nd.hpp"
#include "witness_complex.hpp"
#include "witness_fixture.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <string>
#include <vector>

extern "C" {
struct TdaResult {
  double* data;
  std::size_t len;
  std::size_t cap;
  char* error;
  std::size_t error_len;
  std::uint32_t status;
};
void tda_result_free(TdaResult* result);
double tda_probe_enclosing_ball(const double* points, std::size_t len, std::uint32_t dim, std::uint32_t generic,
                                double* center);
double tda_probe_ball_of_support(const double* points, std::size_t len, std::uint32_t dim, std::uint32_t generic,
                                 double* center);
double tda_probe_simplex_ball(const double* points, std::size_t len, std::uint32_t dim, const std::uint32_t* s,
                              std::size_t m, const double* facet_centers, const double* facet_r2,
                              const std::uint8_t* facet_present, double* center, double* r2_out);
TdaResult tda_probe_cech(const double* points, std::size_t len, std::uint32_t dim, double max_radius,
                         std::int32_t max_simplex_dimension, std::size_t max_simplices);
TdaResult tda_probe_witness(const double* points, std::size_t len, std::uint32_t dim, std::int32_t num_landmarks,
                            double max_alpha_square, std::int32_t max_simplex_dimension);
TdaResult tda_probe_farthest_points(const double* points, std::size_t len, std::uint32_t dim,
                                    std::size_t n_landmarks, std::size_t starting_point);
TdaResult tda_probe_kdtree(const double* coords, std::size_t n, std::uint32_t dim, const double* query,
                           std::size_t k, double radius);
}

namespace {

int scale() {
  const char* s = std::getenv("TDA_DIFF_SCALE");
  const int v = s ? std::atoi(s) : 1;
  return v > 0 ? v : 1;
}

std::uint64_t bits(double x) {
  std::uint64_t u;
  std::memcpy(&u, &x, sizeof u);
  return u;
}

/// xorshift64: uniform in [0, 1).
struct Rng {
  std::uint64_t s;
  explicit Rng(std::uint64_t seed) : s(seed) {}
  double operator()() {
    s ^= s << 13;
    s ^= s >> 7;
    s ^= s << 17;
    return static_cast<double>(s >> 11) / 9007199254740992.0;
  }
};

/// A probe's output: the doubles, or the refusal text.
struct Out {
  std::vector<double> data;
  std::string error;
};

Out take(TdaResult r) {
  Out o;
  if (r.status != 0) o.error.assign(r.error, r.error_len);
  if (r.data) o.data.assign(r.data, r.data + r.len);
  tda_result_free(&r);
  return o;
}

/// A complex as plain data: [vertices..., value-bits] per simplex, in order.
struct Flat {
  std::string error;
  std::vector<std::vector<int>> rows;
  std::vector<std::uint64_t> values;
};

Flat flat_of(const Out& o) {
  Flat f;
  f.error = o.error;
  if (!o.error.empty()) return f;
  const std::size_t count = std::size_t(o.data.at(0));
  std::size_t at = 1;
  for (std::size_t i = 0; i < count; ++i) {
    const std::size_t w = std::size_t(o.data[at++]);
    std::vector<int> row;
    for (std::size_t t = 0; t < w; ++t) row.push_back(int(o.data[at++]));
    f.rows.push_back(row);
    f.values.push_back(bits(o.data[at++]));
  }
  return f;
}

template <class S>
Flat flat_of_cpp(const std::vector<S>& simplices) {
  Flat f;
  for (const auto& s : simplices) {
    f.rows.push_back(s.vertices);
    f.values.push_back(bits(s.filtration));
  }
  return f;
}

bool same(const Flat& a, const Flat& b) { return a.error == b.error && a.rows == b.rows && a.values == b.values; }

struct Count {
  std::uint64_t compared = 0, differing = 0, items = 0;
  void add(bool ok, const std::string& label) {
    ++compared;
    if (!ok && differing++ < 5) std::printf("  DIFF %s\n", label.c_str());
  }
  void print(const char* what) const {
    std::printf("  %s: %llu compared (%llu items), %llu differing\n", what, (unsigned long long)compared,
                (unsigned long long)items, (unsigned long long)differing);
  }
};

bool same_ball(const double* c1, double r1, const double* c2, double r2, int dim) {
  if (bits(r1) != bits(r2)) return false;
  for (int d = 0; d < dim; ++d)
    if (bits(c1[d]) != bits(c2[d])) return false;
  return true;
}

/// A seeded point set of one of ten kinds (the tenth near overflow: squared
/// distances about 1e300 to 1e310, so Gram systems reach infinity and NaN).
std::vector<double> point_set(Rng& u, int dim, std::size_t n, int kind) {
  std::vector<double> pts(n * std::size_t(dim));
  const auto at = [&](std::size_t i, int d) -> double& { return pts[i * std::size_t(dim) + std::size_t(d)]; };
  const double sc = kind == 4 ? 1e-9 : kind == 9 ? std::pow(10.0, 150 + 10 * u()) : 1.0;
  const double offset = kind == 3 ? 1e6 : 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    for (int d = 0; d < dim; ++d) {
      double x = u();
      if (kind == 1) x = std::floor(4 * x) / 4;
      if (kind == 6) x = x < 0.5 ? 0.0 : 1.0;
      at(i, d) = offset + sc * x;
    }
    if (kind == 2) at(i, dim - 1) = 0.5 * at(i, 0);
    if (kind == 5 && i > 0 && u() < 0.4) {
      const std::size_t from = std::size_t(u() * double(i));
      for (int d = 0; d < dim; ++d) at(i, d) = at(from, d);
    }
    if (kind == 7 && i >= 2) {
      const double t = 3 * u() - 1;
      for (int d = 0; d < dim; ++d) at(i, d) = at(0, d) + t * (at(1, d) - at(0, d));
    }
    if (kind == 8) {
      double r2 = 0;
      for (int d = 0; d < dim; ++d) {
        at(i, d) = 2 * at(i, d) - 1;
        r2 += at(i, d) * at(i, d);
      }
      const double r = std::sqrt(r2);
      for (int d = 0; d < dim; ++d) at(i, d) /= r;
    }
  }
  return pts;
}

}  // namespace

TEST(A_enclosing_ball_same_bits_as_the_cpp) {
  Count c, small, forms;
  Rng u(20261015ull);
  const int trials = 5000 * scale();
  for (int trial = 0; trial < trials; ++trial) {
    const int dim = 1 + trial % 12;
    const std::size_t n = 1 + std::size_t((trial / 12) % 16);
    const int kind = (trial / (12 * 16)) % 10;
    const std::vector<double> pts = point_set(u, dim, n, kind);
    const tdageom::BallNd want = tdageom::min_enclosing_ball_nd(pts, dim);
    std::vector<double> got(static_cast<std::size_t>(dim)), gen(static_cast<std::size_t>(dim));
    const double r2 = tda_probe_enclosing_ball(pts.data(), pts.size(), std::uint32_t(dim), 0, got.data());
    const double r2g = tda_probe_enclosing_ball(pts.data(), pts.size(), std::uint32_t(dim), 1, gen.data());
    const std::string label = "A d" + std::to_string(dim) + " n" + std::to_string(n) + " kind" + std::to_string(kind);
    c.add(same_ball(want.center.data(), want.r2, got.data(), r2, dim), label);
    forms.add(same_ball(got.data(), r2, gen.data(), r2g, dim), label + " (stack vs vector)");
    double c3[3] = {0, 0, 0};
    double r2s = 0;
    if (tdageom::min_enclosing_ball_small(pts.data(), n, dim, c3, r2s)) {
      small.add(same_ball(c3, r2s, got.data(), r2, dim), label + " (small)");
    }
  }
  c.print("A against min_enclosing_ball_nd");
  small.print("A against min_enclosing_ball_small (d 1-3)");
  forms.print("A Rust stack form against vector form");
  CHECK(c.differing == 0 && small.differing == 0 && forms.differing == 0);
}

TEST(B_ball_of_support_same_bits_as_the_cpp) {
  Count c, g;
  Rng u(99ull);
  const int trials = 2000 * scale();
  for (int trial = 0; trial < trials; ++trial) {
    const int dim = 1 + trial % 8;
    const int count = 1 + (trial / 8) % (dim + 1);
    const int kind = (trial / 72) % 5;
    std::vector<double> pts(std::size_t(count * dim));
    for (auto& x : pts) x = u();
    const auto at = [&](int i, int d) -> double& { return pts[std::size_t(i * dim + d)]; };
    if (kind == 1 && count >= 2) {
      const int j = 1 + int(u() * (count - 1));
      for (int d = 0; d < dim; ++d) at(j, d) = at(0, d);
    }
    if (kind == 2 && count >= 3)
      for (int i = 2; i < count; ++i) {
        const double t = u() * 3 - 1;
        for (int d = 0; d < dim; ++d) at(i, d) = at(0, d) + t * (at(1, d) - at(0, d));
      }
    if (kind == 3 && count >= 4)
      for (int i = 3; i < count; ++i) {
        const double a = u(), b = u();
        for (int d = 0; d < dim; ++d) at(i, d) = at(0, d) + a * (at(1, d) - at(0, d)) + b * (at(2, d) - at(0, d));
      }
    if (kind == 4 && count >= 3)
      for (int i = 2; i < count; ++i) {
        const double t = u();
        for (int d = 0; d < dim; ++d) at(i, d) = at(0, d) + t * (at(1, d) - at(0, d)) + 1e-13 * u();
      }
    std::vector<const double*> support(static_cast<std::size_t>(count));
    for (int i = 0; i < count; ++i) support[std::size_t(i)] = pts.data() + i * dim;
    const tdageom::BallNd want = tdageom::detail_nd::ball_of_support(support, dim);
    std::vector<double> got(static_cast<std::size_t>(dim)), gen(static_cast<std::size_t>(dim));
    const double r2 = tda_probe_ball_of_support(pts.data(), pts.size(), std::uint32_t(dim), 0, got.data());
    const double r2g = tda_probe_ball_of_support(pts.data(), pts.size(), std::uint32_t(dim), 1, gen.data());
    const std::string label = "B d" + std::to_string(dim) + " kind" + std::to_string(kind);
    c.add(same_ball(want.center.data(), want.r2, got.data(), r2, dim), label);
    g.add(same_ball(want.center.data(), want.r2, gen.data(), r2g, dim), label + " (vector form)");
  }
  c.print("B ball_of_support (stack form)");
  g.print("B ball_of_support (vector form)");
  CHECK(c.differing == 0 && g.differing == 0);
}

namespace {

void compare_cech(Count& c, const std::string& label, const std::vector<double>& pts, int dim, double max_radius,
                  int max_dim, std::size_t budget = 3000000) {
  Flat want;
  try {
    want = flat_of_cpp(tdageom::cech_complex(pts, dim, max_radius, max_dim, budget));
  } catch (const std::exception& e) {
    want.error = e.what();
  }
  const Flat got = flat_of(take(tda_probe_cech(pts.data(), pts.size(), std::uint32_t(dim), max_radius, max_dim, budget)));
  c.items += want.rows.size();
  c.add(same(want, got), "C " + label + ": " + std::to_string(want.rows.size()) + " vs " +
                             std::to_string(got.rows.size()) + " simplices, errors '" + want.error + "' / '" +
                             got.error + "'");
}

std::vector<double> embed(const std::vector<double>& p2, int dim) {
  std::vector<double> out;
  for (std::size_t i = 0; i < p2.size(); i += 2) {
    const double x = p2[i], y = p2[i + 1];
    for (int d = 0; d < dim; ++d)
      out.push_back(d == 0 ? 0.6 * x - 0.8 * y : d == 1 ? 0.8 * x + 0.6 * y : (d == 2 ? 0.25 * x : 0.0));
  }
  return out;
}

}  // namespace

TEST(C_cech_complex_same_simplices_and_bits_as_the_cpp) {
  Count c;
  Rng u(4242ull);
  const int reps = 2 * scale();
  for (int dim = 1; dim <= 8; ++dim) {
    for (int rep = 0; rep < reps; ++rep) {
      const int n = 10 + int(u() * 30);
      std::vector<double> pts(std::size_t(n * dim));
      for (auto& x : pts) x = u();
      const double spacing = std::pow(1.0 / n, 1.0 / dim);
      const double radius = (0.4 + 0.8 * u()) * spacing * std::sqrt(double(dim)) * 0.5;
      compare_cech(c, "uniform d" + std::to_string(dim), pts, dim, radius, std::min(dim + 1, 4));
    }
  }
  std::vector<double> grid, circle, grid3, c12, c8, rot;
  for (int i = 0; i < 9; ++i)
    for (int j = 0; j < 9; ++j) grid.insert(grid.end(), {0.1 * i, 0.1 * j});
  for (int i = 0; i < 24; ++i) circle.insert(circle.end(), {std::cos(i * M_PI / 12), std::sin(i * M_PI / 12)});
  for (int i = 0; i < 5; ++i)
    for (int j = 0; j < 5; ++j)
      for (int k = 0; k < 5; ++k) grid3.insert(grid3.end(), {0.1 * i, 0.1 * j, 0.1 * k});
  for (int i = 0; i < 12; ++i) c12.insert(c12.end(), {std::cos(i * M_PI / 6), std::sin(i * M_PI / 6)});
  for (int i = 0; i < 8; ++i)
    c8.insert(c8.end(), {0.3 + 0.7 * std::cos(i * M_PI / 4), 0.1 + 0.7 * std::sin(i * M_PI / 4)});
  for (std::size_t i = 0; i < grid.size(); i += 2)
    rot.insert(rot.end(), {std::cos(M_PI / 6) * grid[i] - std::sin(M_PI / 6) * grid[i + 1],
                           std::sin(M_PI / 6) * grid[i] + std::cos(M_PI / 6) * grid[i + 1]});
  compare_cech(c, "grid 9x9", grid, 2, 0.12, 3);
  compare_cech(c, "circle 24", circle, 2, 0.6, 3);
  compare_cech(c, "grid 5^3", grid3, 3, 0.12, 3);
  for (int dim = 3; dim <= 8; ++dim) {
    compare_cech(c, "grid 9x9 in R^" + std::to_string(dim), embed(grid, dim), dim, 0.12, 3);
    compare_cech(c, "circle in R^" + std::to_string(dim), embed(circle, dim), dim, 0.6, 3);
  }
  compare_cech(c, "circle 12 whole", c12, 2, 1.01, 5);
  compare_cech(c, "circle 8 off-center whole", c8, 2, 0.71, 6);
  compare_cech(c, "circle 12 in R^5 whole", embed(c12, 5), 5, 1.01, 5);
  compare_cech(c, "grid 9x9 squares", grid, 2, 0.075, 5);
  compare_cech(c, "grid 5^3 cubes", grid3, 3, 0.09, 5);
  compare_cech(c, "grid 9x9 rotated 30 squares", rot, 2, 0.075, 5);
  std::vector<double> rep, line, lat, big, mid;
  for (int i = 0; i < 20; ++i) {
    const double x = u(), y = u(), z = u();
    rep.insert(rep.end(), {x, y, z, x, y, z});
  }
  for (int i = 0; i < 30; ++i) {
    const double t = std::round(u() * 64) / 64;
    line.insert(line.end(), {t, 2 * t, 3 * t, -t});
  }
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
      for (int k = 0; k < 4; ++k) lat.insert(lat.end(), {double(i), double(j), double(k)});
  for (int i = 0; i < 8; ++i) big.insert(big.end(), {1e200 * u(), 1e200 * u(), 1e200 * u()});
  for (int i = 0; i < 8; ++i) mid.insert(mid.end(), {1e154 * u(), 1e154 * u(), 1e154 * u()});
  const double inf = std::numeric_limits<double>::infinity();
  compare_cech(c, "doubled 3d", rep, 3, 0.3, 3);
  compare_cech(c, "collinear in R^4", line, 4, 0.4, 4);
  compare_cech(c, "integer lattice 4^3", lat, 3, 1.0, 3);
  compare_cech(c, "all equal", std::vector<double>(5 * 12, 0.25), 5, 1.0, 4);
  compare_cech(c, "overflow 1e200 radius inf", big, 3, inf, 3);
  compare_cech(c, "overflow 1e154 radius inf", mid, 3, inf, 3);
  // Clouds near 1e154: squared distances finite, Gram systems overflowing, so
  // some balls from scratch are NaN and std::max's NaN rule decides whether
  // their simplices are kept (they are not).
  for (int t = 0; t < 50 * scale(); ++t) {
    const int dim = 2 + t % 4;
    const int n = 6 + t % 5;
    const double sc = std::pow(10.0, 150 + 10 * u());
    std::vector<double> huge(std::size_t(n * dim));
    for (auto& x : huge) x = sc * u();
    compare_cech(c, "near overflow d" + std::to_string(dim), huge, dim, inf, 4);
  }
  // The budget: exactly the size of the complex passes, one less is refused.
  {
    const std::size_t size = tdageom::cech_complex(grid3, 3, 0.12, 3).size();
    compare_cech(c, "budget at the size", grid3, 3, 0.12, 3, size);
    compare_cech(c, "budget one below the size", grid3, 3, 0.12, 3, size - 1);
  }
  compare_cech(c, "budget", grid3, 3, 0.5, 3);
  compare_cech(c, "budget at the vertices", grid3, 3, 0.5, 3, 100);
  compare_cech(c, "budget at the edges", grid3, 3, 0.5, 3, 130);
  compare_cech(c, "radius 0", grid, 2, 0.0, 2);
  compare_cech(c, "radius NaN", grid, 2, std::nan(""), 2);
  compare_cech(c, "max_dim -1", grid, 2, 0.1, -1);
  compare_cech(c, "max_dim 0", grid, 2, 0.1, 0);
  compare_cech(c, "dim 0", grid, 0, 0.1, 2);
  compare_cech(c, "length", std::vector<double>(7, 0.0), 2, 0.1, 2);
  c.print("C cech_complex");
  CHECK(c.differing == 0);
}

TEST(D_simplex_ball_same_bits_as_the_cpp) {
  Count c;
  Rng u(777ull);
  const int trials = 2000 * scale();
  for (int trial = 0; trial < trials; ++trial) {
    const int dim = 1 + trial % 8;
    const int m = 3 + (trial / 8) % 4;
    const int n = m + 3;
    const int kind = (trial / 32) % 3;
    std::vector<double> pts(std::size_t(n * dim));
    for (auto& x : pts) x = kind == 1 ? std::floor(3 * u()) / 3 : u();
    if (kind == 2)
      for (int d = 0; d < dim; ++d) pts[std::size_t(dim + d)] = pts[std::size_t(d)];
    std::vector<int> s(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) s[std::size_t(i)] = i;
    for (int i = n - 1; i > 0; --i) std::swap(s[std::size_t(i)], s[std::size_t(u() * (i + 1))]);
    s.resize(std::size_t(m));
    std::sort(s.begin(), s.end());
    std::vector<double> fc(std::size_t(m * dim));
    std::vector<double> fr(static_cast<std::size_t>(m));
    std::vector<std::uint8_t> fp(static_cast<std::size_t>(m));
    const bool none = trial % 5 == 0;
    for (int j = 0; j < m; ++j) {
      std::vector<double> facet;
      for (int t = 0; t < m; ++t)
        if (t != j)
          facet.insert(facet.end(), pts.begin() + s[std::size_t(t)] * dim, pts.begin() + (s[std::size_t(t)] + 1) * dim);
      tdageom::BallNd b = tdageom::min_enclosing_ball_nd(facet, dim);
      if (u() < 0.5) b.r2 *= 4;
      for (int d = 0; d < dim; ++d) fc[std::size_t(j * dim + d)] = b.center[std::size_t(d)];
      fr[std::size_t(j)] = b.r2;
      fp[std::size_t(j)] = none ? 0 : (u() < 0.85 ? 1 : 0);
    }
    std::vector<double> wc(static_cast<std::size_t>(dim)), gc(static_cast<std::size_t>(dim));
    double wr2 = 0, gr2 = 0;
    tdageom::detail_cech::BallScratch scratch;
    const double wr = tdageom::detail_cech::simplex_ball(
        pts, dim, s.data(), m,
        [&](int j, double& r2) -> const double* {
          if (!fp[std::size_t(j)]) return nullptr;
          r2 = fr[std::size_t(j)];
          return &fc[std::size_t(j * dim)];
        },
        wc.data(), wr2, scratch);
    std::vector<std::uint32_t> su(s.begin(), s.end());
    const double gr = tda_probe_simplex_ball(pts.data(), pts.size(), std::uint32_t(dim), su.data(), std::size_t(m),
                                             fc.data(), fr.data(), fp.data(), gc.data(), &gr2);
    c.add(same_ball(wc.data(), wr2, gc.data(), gr2, dim) && bits(wr) == bits(gr),
          "D d" + std::to_string(dim) + " m" + std::to_string(m) + " kind" + std::to_string(kind));
  }
  c.print("D simplex_ball");
  CHECK(c.differing == 0);
}

TEST(E_power_sphere_same_bits_as_the_cpp) {
  Count c;
  Rng u(31337ull);
  const int trials = 4000 * scale();
  for (int trial = 0; trial < trials; ++trial) {
    const std::size_t count = 1 + std::size_t(trial % 4);
    const int kind = (trial / 4) % 9;
    const double big = kind == 6 ? std::pow(10.0, 150 + 10 * u()) : 1.0;
    // Kind 7: the last point off the flat of the others by 1e-3 to 1e-14,
    // weights from 0 to 1e-2 at random scales, so pivots and residuals land on
    // both sides of the 1e-12 and 1e-6 tolerances.
    // Kind 8: the last point a copy of an earlier one moved by 1e-3 to 1e-14,
    // its weight the same or nearly, so the reduced sphere nearly satisfies
    // the dropped point and the tolerances decide.
    const double eps = kind == 7 || kind == 8 ? std::pow(10.0, -3 - 11 * u()) : 0.0;
    tdageom::WeightedPoint want_in[4];
    tdageom::rs::WeightedPoint got_in[4];
    for (std::size_t i = 0; i < count; ++i) {
      double p[3] = {big * u(), big * u(), big * u()};
      double w = kind == 0 ? 0.0 : 0.1 * big * big * u();
      if (kind == 2 && i >= 2) {  // collinear
        const double t = 3 * u() - 1;
        for (int d = 0; d < 3; ++d) p[d] = want_in[0].p[std::size_t(d)] + t * (want_in[1].p[std::size_t(d)] - want_in[0].p[std::size_t(d)]);
      }
      if (kind == 3 && i >= 3) {  // coplanar
        const double a = u(), b = u();
        for (int d = 0; d < 3; ++d)
          p[d] = want_in[0].p[std::size_t(d)] + a * (want_in[1].p[std::size_t(d)] - want_in[0].p[std::size_t(d)]) +
                 b * (want_in[2].p[std::size_t(d)] - want_in[0].p[std::size_t(d)]);
      }
      if (kind == 4 && i >= 1 && u() < 0.5) {  // repeated
        for (int d = 0; d < 3; ++d) p[d] = want_in[0].p[std::size_t(d)];
      }
      if (kind == 7 && i >= 2 && i + 1 == count) {  // nearly dependent
        const double a = u(), b = i >= 3 ? u() : 0.0;
        for (int d = 0; d < 3; ++d)
          p[d] = want_in[0].p[std::size_t(d)] + a * (want_in[1].p[std::size_t(d)] - want_in[0].p[std::size_t(d)]) +
                 b * (want_in[2].p[std::size_t(d)] - want_in[0].p[std::size_t(d)]) + eps * (u() - 0.5);
        w = u() < 0.3 ? 0.0 : std::pow(10.0, -2 - 12 * u());
      }
      if (kind == 8 && i >= 1 && i + 1 == count) {  // nearly repeated
        const std::size_t j = std::size_t(u() * double(i));
        for (int d = 0; d < 3; ++d) p[d] = want_in[j].p[std::size_t(d)] + eps * (u() - 0.5);
        w = want_in[j].w * (1 + (u() < 0.5 ? 0.0 : eps * (u() - 0.5)));
      }
      if (kind == 5 && i == 3) {  // a sliver: nearly coplanar
        for (int d = 0; d < 3; ++d)
          p[d] = 0.5 * (want_in[0].p[std::size_t(d)] + want_in[1].p[std::size_t(d)]) + 1e-9 * u();
      }
      want_in[i] = tdageom::WeightedPoint{{p[0], p[1], p[2]}, w};
      got_in[i] = tdageom::rs::WeightedPoint{{p[0], p[1], p[2]}, w};
    }
    const tdageom::Ball want = tdageom::power_sphere(want_in, count);
    const tdageom::rs::Ball got = tdageom::rs::power_sphere(got_in, count);
    c.add(same_ball(want.center.data(), want.r2, got.center.data(), got.r2, 3),
          "E count " + std::to_string(count) + " kind " + std::to_string(kind));
  }
  CHECK_THROWS(tdageom::rs::power_sphere(static_cast<const tdageom::rs::WeightedPoint*>(nullptr), 0));
  c.print("E power_sphere");
  CHECK(c.differing == 0);
}

TEST(F_farthest_point_sampling_same_landmarks_as_the_cpp) {
  Count c;
  Rng u(5150ull);
  const int trials = 200 * scale();
  for (int trial = 0; trial < trials; ++trial) {
    const int dim = 1 + trial % 8;
    const int kind = (trial / 8) % 4;
    const std::size_t n = 1 + std::size_t(u() * 300);
    std::vector<double> pts(n * std::size_t(dim));
    for (auto& x : pts) x = u();
    if (kind == 1)
      for (auto& x : pts) x = std::floor(5 * x);
    if (kind == 2)
      for (std::size_t i = 1; i < n; ++i)
        if (u() < 0.3) {
          const std::size_t from = std::size_t(u() * double(i));
          for (int d = 0; d < dim; ++d) pts[i * std::size_t(dim) + std::size_t(d)] = pts[from * std::size_t(dim) + std::size_t(d)];
        }
    if (kind == 3)
      for (auto& x : pts) x = 0.5;
    const std::size_t k = 1 + std::size_t(u() * 1.2 * double(n));
    const std::size_t start = std::size_t(u() * double(n));
    const std::vector<int> want = tdageom::choose_n_farthest_points(pts, dim, k, start);
    const Out got = take(tda_probe_farthest_points(pts.data(), pts.size(), std::uint32_t(dim), k, start));
    std::vector<int> gi;
    for (const double x : got.data) gi.push_back(int(x));
    c.items += want.size();
    c.add(got.error.empty() && gi == want, "F d" + std::to_string(dim) + " kind" + std::to_string(kind));
  }
  c.print("F choose_n_farthest_points");
  CHECK(c.differing == 0);
}

TEST(G_kdtree_same_neighbours_as_the_cpp) {
  Count c;
  Rng u(8080ull);
  const int clouds = 20 * scale();
  for (int trial = 0; trial < clouds; ++trial) {
    const int dim = 2 + trial % 2;
    const int kind = (trial / 2) % 3;
    std::vector<double> pts;
    if (kind == 0) {  // a grid, shuffled: ties everywhere
      const int side = dim == 2 ? 12 : 6;
      std::vector<std::vector<double>> rows;
      for (int i = 0; i < side * side * (dim == 3 ? side : 1); ++i) {
        std::vector<double> p;
        int r = i;
        for (int d = 0; d < dim; ++d) {
          p.push_back(double(r % side));
          r /= side;
        }
        rows.push_back(p);
      }
      for (std::size_t i = rows.size() - 1; i > 0; --i) std::swap(rows[i], rows[std::size_t(u() * double(i + 1))]);
      for (const auto& p : rows) pts.insert(pts.end(), p.begin(), p.end());
    } else {
      const std::size_t n = 50 + std::size_t(u() * 300);
      for (std::size_t i = 0; i < n * std::size_t(dim); ++i) pts.push_back(kind == 1 ? u() : std::floor(4 * u()));
    }
    const std::size_t n = pts.size() / std::size_t(dim);
    tdageom::KDTree tree(pts.data(), n, dim);
    for (int q = 0; q < 30; ++q) {
      std::vector<double> query(static_cast<std::size_t>(dim));
      for (auto& x : query) x = kind == 0 ? std::floor(u() * 13) - 0.5 * (q % 2) : u() * (kind == 2 ? 4 : 1);
      const std::size_t k = 1 + std::size_t(u() * double(n));
      const auto want = tree.knn(query.data(), k);
      const Out got = take(tda_probe_kdtree(pts.data(), n, std::uint32_t(dim), query.data(), k, std::nan("")));
      bool ok = got.error.empty() && got.data.size() == 2 * want.size();
      for (std::size_t i = 0; ok && i < want.size(); ++i)
        ok = std::size_t(got.data[2 * i]) == want[i].index && bits(got.data[2 * i + 1]) == bits(want[i].dist2);
      c.items += want.size();
      c.add(ok, "G knn d" + std::to_string(dim) + " kind" + std::to_string(kind));
      const double r = u() * (kind == 0 ? 3.0 : 0.4);
      const auto want_r = tree.range(query.data(), r);
      const Out got_r = take(tda_probe_kdtree(pts.data(), n, std::uint32_t(dim), query.data(), 0, r));
      ok = got_r.error.empty() && got_r.data.size() == 2 * want_r.size();
      for (std::size_t i = 0; ok && i < want_r.size(); ++i)
        ok = std::size_t(got_r.data[2 * i]) == want_r[i].index && bits(got_r.data[2 * i + 1]) == bits(want_r[i].dist2);
      c.items += want_r.size();
      c.add(ok, "G range d" + std::to_string(dim) + " kind" + std::to_string(kind));
    }
  }
  c.print("G kd-tree knn and range");
  CHECK(c.differing == 0);
}

namespace {

void compare_witness(Count& c, const std::string& label, const std::vector<double>& pts, int dim, int nl, double a,
                     int max_dim) {
  Flat want;
  try {
    const tdageom::WitnessComplex w = tdageom::euclidean_weak_witness_complex_by_dimension(pts, dim, nl, a, max_dim);
    want = flat_of_cpp(tdageom::witness_simplices(w));
  } catch (const std::exception& e) {
    want.error = e.what();
  }
  const Flat got =
      flat_of(take(tda_probe_witness(pts.data(), pts.size(), std::uint32_t(dim > 0 ? dim : 0), nl, a, max_dim)));
  c.items += want.rows.size();
  c.add(same(want, got), "H " + label + ": " + std::to_string(want.rows.size()) + " vs " +
                             std::to_string(got.rows.size()) + ", errors '" + want.error + "' / '" + got.error + "'");
}

}  // namespace

TEST(H_witness_complex_same_records_as_the_cpp) {
  Count c;
  for (const auto& w : witness_fixture_cases())
    compare_witness(c, w.name, w.points, w.dim, w.num_landmarks, w.max_alpha_square, w.max_simplex_dimension);
  Rng u(5151ull);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const int trials = 40 * scale();
  for (int trial = 0; trial < trials; ++trial) {
    const int dim = 1 + trial % 8;
    const int kind = (trial / 8) % 5;
    const int n = 1 + int(u() * (trial % 3 == 0 ? 400 : 120));
    std::vector<double> pts(std::size_t(n * dim));
    for (auto& x : pts) x = u();
    if (kind == 1)
      for (auto& x : pts) x = std::floor(5 * x);
    if (kind == 2)
      for (int i = 1; i < n; ++i)
        if (u() < 0.3) {
          const int from = int(u() * i);
          for (int d = 0; d < dim; ++d) pts[std::size_t(i * dim + d)] = pts[std::size_t(from * dim + d)];
        }
    if (kind == 3)
      for (auto& x : pts) x = 0.5;
    if (kind == 4)
      for (auto& x : pts) x = 1e6 + 1e-3 * x;
    int nl = 1 + int(u() * (u() < 0.5 ? 20 : 150));
    const double r = u();
    const double s2 = kind == 1 ? 25.0 : kind == 4 ? 1e-6 : 1.0;
    const double a = r < 0.1 ? 0.0 : r < 0.15 ? inf : r < 0.18 ? nan : s2 * 0.02 * u();
    int max_dim = int(u() * 5);
    if (!(a < 0.5) || kind == 1 || kind == 3) {
      nl = std::min(nl, kind == 1 && a < 0.5 ? 30 : 14);
      max_dim = std::min(max_dim, 3);
    }
    compare_witness(c, "seeded " + std::to_string(trial), pts, dim, nl, a, max_dim);
  }
  for (int side = 9; side <= 9 + scale(); ++side) {  // the kd-tree path on grids
    std::vector<double> g2, g3, doubled;
    for (int i = 0; i < side; ++i)
      for (int j = 0; j < side; ++j) g2.insert(g2.end(), {double(i), double(j)});
    for (int i = 0; i < side / 2; ++i)
      for (int j = 0; j < side / 2; ++j)
        for (int k = 0; k < side; ++k) g3.insert(g3.end(), {double(i), double(j), double(k)});
    for (std::size_t i = 0; i < g2.size(); i += 2) doubled.insert(doubled.end(), {g2[i], g2[i + 1], g2[i], g2[i + 1]});
    for (const double a : {0.0, 0.5, 1.0}) {
      compare_witness(c, "grid2d " + std::to_string(side), g2, 2, 65 + 3 * side, a, 2);
      compare_witness(c, "grid3d " + std::to_string(side), g3, 3, 65 + 2 * side, a, 2);
      compare_witness(c, "doubled grid2d " + std::to_string(side), doubled, 2, 70 + 2 * side, a, 2);
    }
  }
  // The builder's refusals, by message.
  const std::vector<double> p = {0.0, 1.0, 2.0, 3.0};
  compare_witness(c, "dim 0", p, 0, 2, 0.1, 2);
  compare_witness(c, "length", {0.0, 1.0, 2.0}, 2, 2, 0.1, 2);
  compare_witness(c, "landmarks 0", p, 2, 0, 0.1, 2);
  compare_witness(c, "no point", {}, 2, 2, 0.1, 2);
  compare_witness(c, "relaxation negative", p, 2, 2, -0.1, 2);
  compare_witness(c, "max_dim negative", p, 2, 2, 0.1, -1);
  compare_witness(c, "NaN coordinate", {0.0, nan, 1.0, 1.0}, 2, 2, 0.1, 2);
  compare_witness(c, "infinite coordinate", {0.0, inf, 1.0, 1.0}, 2, 2, 0.1, 2);
  c.print("H witness complex");
  CHECK(c.differing == 0);
}

TEST(I_delaunay_cech_values_are_the_oracle_rule_on_the_same_triangulation) {
  Count c;
  Rng u(6060ull);
  const int trials = 10 * scale();
  for (int trial = 0; trial < trials; ++trial) {
    const int dim = 1 + trial % 3;
    const int kind = (trial / 3) % 3;
    const std::size_t n = 20 + std::size_t(u() * 200);
    std::vector<double> pts(n * std::size_t(dim));
    for (auto& x : pts) x = kind == 1 ? std::floor(6 * u()) / 6 : u();
    if (kind == 2)
      for (auto& x : pts) x = 1e6 + x;
    const tdageom::DelaunayCechFiltration dc = tdageom::delaunay_cech_filtration(pts, dim);
    const tdageom::AlphaFiltration& f = dc.filtration;
    // The oracle's rule on the same faces: edges, then simplices from their
    // facets' balls, then the same repair sweep.
    std::vector<double> centers, r2s, lower_centers, lower_r2s;
    std::vector<double> values[4];
    values[0].assign(f.count(0), 0.0);
    tdageom::detail_cech::BallScratch scratch;
    const auto point = [&](int v) { return pts.data() + std::size_t(v) * std::size_t(dim); };
    for (int d = 1; d <= f.dimension; ++d) {
      lower_centers.swap(centers);
      lower_r2s.swap(r2s);
      const std::size_t count = f.count(d), m = std::size_t(d) + 1;
      centers.assign(count * std::size_t(dim), 0.0);
      r2s.assign(count, 0.0);
      values[d].resize(count);
      for (std::size_t i = 0; i < count; ++i) {
        const int* s = &f.simplices[d][i * m];
        if (d == 1) {
          values[d][i] = tdageom::detail_cech::edge_ball(point(s[0]), point(s[1]), dim, &centers[i * std::size_t(dim)], r2s[i]);
          continue;
        }
        const std::uint32_t* facets = &f.facets[d][i * m];
        values[d][i] = tdageom::detail_cech::simplex_ball(
            pts, dim, s, int(m),
            [&](int j, double& fr2) {
              fr2 = lower_r2s[facets[j]];
              return &lower_centers[std::size_t(facets[j]) * std::size_t(dim)];
            },
            &centers[i * std::size_t(dim)], r2s[i], scratch);
      }
    }
    for (int d = 1; d <= f.dimension; ++d) {
      const std::size_t m = std::size_t(d) + 1;
      for (std::size_t i = 0; i < f.count(d); ++i) {
        double v = values[d][i];
        for (std::size_t skip = 0; skip < m; ++skip) v = std::max(v, values[d - 1][f.facets[d][i * m + skip]]);
        values[d][i] = v;
      }
    }
    bool ok = true;
    for (int d = 0; d <= f.dimension; ++d) {
      c.items += f.values[d].size();
      for (std::size_t i = 0; ok && i < f.values[d].size(); ++i) ok = bits(f.values[d][i]) == bits(values[d][i]);
    }
    c.add(ok, "I d" + std::to_string(dim) + " kind" + std::to_string(kind));
  }
  c.print("I Delaunay–Čech values");
  CHECK(c.differing == 0);
}
