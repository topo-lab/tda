// The Delaunay–Čech builder (delaunay_cech.hpp, the oracle of the Rust port; src/geom until 2026-10-15) and the facet-reuse
// value rule it shares with the full Čech builder (src/geom/cech_complex.hpp).
//
// FAILURE LIST, written before either piece of code. "how" names the check.
//  D1  a Delaunay face missing, or a simplex that is not a face of the
//      triangulation, after padding 1D/2D input to 3D, merging duplicates,
//      reordering for Geogram, or on a lower-rank path ......... empty spheres,
//      every face of every top cell, Euler characteristic 1
//  D2  a value that is not the full Čech builder's value for the same simplex,
//      bit for bit (another MEB call, another point order, another reuse
//      decision, the squared radius) ............... map lookup, == on doubles
//  D3  a Delaunay–Čech simplex at or below the cutoff missing from the full
//      Čech complex, or present there and dropped here ........... set checks
//  D4  the cutoff: a simplex above maxRadius kept, a face of a kept simplex
//      dropped, the dimension cap off by one, maxRadius = +Infinity not the
//      whole triangulation .................................... closure, caps
//  D5  a face valued above one of its cofaces (the Delaunay–Čech output must
//      be a filtration; on general-position clouds no repair may be needed,
//      and the full Čech builder must have no inversion there either)
//  D6  the full Čech builder changed beyond its value rule: another simplex
//      set, values moved by more than rounding, other messages ... against the
//      frozen pre-change builder (cech_reference.hpp)
//  D7  degenerate input: exact duplicates (one vertex per point, the smallest
//      index; Geogram's 3D walk can run away on repeated points, so they must
//      never reach it), all points equal, collinear, coplanar, cospherical
//      lattices ................................ vertex sets, shapes, Euler
//  D8  nondeterminism: Geogram randomizes its insertion order and, on
//      cocircular input in 2D, its triangulation; two calls must agree bit
//      for bit ...................................................... repeats
//  D9  far from the origin or at a small scale, the complex is not the same
//      complex ............................................ translated/scaled
//  D10 validation: dimension outside 1..3, a length that is not a multiple of
//      the dimension, no point, a non-finite coordinate (it would reach
//      Geogram and the coordinate sort of the value rule), a non-positive or
//      NaN radius, a negative dimension cap ............................ throws
//
// The persistence half of the contract (same diagram as the full Čech complex,
// GUDHI's DelaunayCechComplex as an external check, the public entry points)
// is end to end, in test/delaunay_cech.test.mjs.
#include "tdd.hpp"

#include "cech_complex.hpp"
#include "delaunay_cech.hpp"
#include "../../src/geom/regular_triangulation.hpp"
#include "cech_fixture.hpp"
#include "cech_reference.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <string>
#include <vector>

namespace tdageom {
// The Delaunay–Čech complex as a list (each dimension in lexicographic order,
// vertices ascending), for comparison with the oracle's cech_complex(). It was
// in src/geom/delaunay_cech.hpp until 2026-10-15, when cech_complex.hpp (whose
// Simplex it returns) moved here as an oracle; the module never called it.
inline std::vector<Simplex> delaunay_cech_complex(const std::vector<double>& points, int dim,
                                                  double max_radius, int max_simplex_dimension) {
  detail_dcech::validate_cutoff(max_radius, max_simplex_dimension);
  const DelaunayCechFiltration dc = delaunay_cech_filtration(points, dim);
  const AlphaFiltration& f = dc.filtration;
  std::vector<Simplex> out;
  for (int d = 0; d <= std::min(f.dimension, max_simplex_dimension); ++d) {
    for (std::size_t i = 0; i < f.count(d); ++i) {
      if (!(f.values[d][i] <= max_radius)) continue;
      const int* row = &f.simplices[d][i * (std::size_t(d) + 1)];
      out.push_back({std::vector<int>(row, row + d + 1), f.values[d][i]});
    }
  }
  return out;
}
}  // namespace tdageom

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kPi = 3.14159265358979323846;
using Key = std::vector<int>;

std::vector<double> cloud(int n, int dim, std::uint64_t seed, double scale = 1.0,
                          double offset = 0.0) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0, 1);
  std::vector<double> p(std::size_t(n) * std::size_t(dim));
  for (auto& x : p) x = offset + scale * u(rng);
  return p;
}

std::map<Key, double> as_map(const std::vector<tdageom::Simplex>& list) {
  std::map<Key, double> m;
  for (const auto& s : list) {
    Key k = s.vertices;
    std::sort(k.begin(), k.end());
    m[k] = s.filtration;
  }
  return m;
}

/// Every simplex of a Delaunay–Čech filtration (no cutoff), with its value.
std::map<Key, double> all_simplices(const tdageom::DelaunayCechFiltration& dc) {
  std::map<Key, double> m;
  const auto& f = dc.filtration;
  for (int d = 0; d <= f.dimension; ++d) {
    for (std::size_t i = 0; i < f.count(d); ++i) {
      const int* row = &f.simplices[d][i * (std::size_t(d) + 1)];
      m[Key(row, row + d + 1)] = f.values[d][i];
    }
  }
  return m;
}

std::vector<Key> faces_of(const Key& s) {
  std::vector<Key> out;
  const int m = int(s.size());
  for (unsigned mask = 1; mask < (1u << m); ++mask) {
    Key f;
    for (int j = 0; j < m; ++j)
      if (mask & (1u << j)) f.push_back(s[j]);
    out.push_back(f);
  }
  return out;
}

long euler(const std::map<Key, double>& m) {
  long chi = 0;
  for (const auto& kv : m) chi += (kv.first.size() % 2 == 1) ? 1 : -1;
  return chi;
}

/// Circumsphere (center in the affine hull) of up to 4 points, by the same
/// routine the MEB code uses; tests only.
tdageom::BallNd circumsphere(const std::vector<double>& pts, int dim, const Key& s) {
  std::vector<const double*> support;
  for (int v : s) support.push_back(pts.data() + std::size_t(v) * dim);
  return tdageom::detail_nd::circumsphere(support, dim);
}

/// D1: the top cells have empty circumspheres (up to rounding), every face of
/// a top cell is present, nothing else is, and the complex is a ball.
void check_is_delaunay(const std::vector<double>& pts, int dim, const std::string& what) {
  const tdageom::DelaunayCechFiltration dc = tdageom::delaunay_cech_filtration(pts, dim);
  const auto all = all_simplices(dc);
  const int top = dc.filtration.dimension;
  const std::size_t n = pts.size() / std::size_t(dim);
  std::set<Key> implied;
  int nonempty = 0;
  for (std::size_t i = 0; i < dc.filtration.count(top); ++i) {
    const int* row = &dc.filtration.simplices[top][i * (std::size_t(top) + 1)];
    const Key cell(row, row + top + 1);
    for (const Key& f : faces_of(cell)) implied.insert(f);
    if (top == 0) continue;
    const tdageom::BallNd b = circumsphere(pts, dim, cell);
    for (std::size_t q = 0; q < n; ++q) {
      if (std::find(cell.begin(), cell.end(), int(q)) != cell.end()) continue;
      const double d2 = tdageom::detail_nd::dist2(pts.data() + q * std::size_t(dim), b.center.data(), dim);
      if (d2 < b.r2 * (1 - 1e-9)) ++nonempty;
    }
  }
  if (nonempty) std::printf("  %s: %d points strictly inside a top cell's circumsphere\n", what.c_str(), nonempty);
  CHECK(nonempty == 0);
  std::size_t missing = 0, extra = 0;
  for (const Key& k : implied) missing += all.count(k) == 0;
  for (const auto& kv : all) extra += implied.count(kv.first) == 0;
  if (missing || extra) std::printf("  %s: %zu faces missing, %zu extra\n", what.c_str(), missing, extra);
  CHECK(missing == 0);
  CHECK(extra == 0);
  CHECK(euler(all) == 1);
}

}  // namespace

//---------------------------------------------------------------------------
// D1: the triangulation
//---------------------------------------------------------------------------

TEST(faces_are_those_of_an_empty_sphere_triangulation) {
  for (std::uint64_t seed = 1; seed <= 6; ++seed) {
    check_is_delaunay(cloud(150, 2, seed), 2, "2D seed " + std::to_string(seed));
    check_is_delaunay(cloud(90, 3, 100 + seed), 3, "3D seed " + std::to_string(seed));
  }
  check_is_delaunay(cloud(40, 1, 7), 1, "1D");
  // far from the origin, at a small scale
  check_is_delaunay(cloud(80, 3, 8, 1e-3, 1e6), 3, "3D offset 1e6 scale 1e-3");
}

TEST(lower_rank_inputs_take_the_lower_rank_paths) {
  // collinear, in 2D and 3D, on an axis and slanted: a path through the
  // points in line order, n - 1 edges
  for (int dim = 2; dim <= 3; ++dim) {
    for (int slant = 0; slant <= 1; ++slant) {
      std::mt19937_64 rng(31 + dim + 2 * slant);
      std::uniform_real_distribution<double> u(0, 1);
      const int n = 25;
      std::vector<double> pts;
      std::vector<std::pair<double, int>> order;
      for (int i = 0; i < n; ++i) {
        const double t = u(rng);
        order.push_back({t, i});
        pts.push_back(t);
        pts.push_back(slant ? 0.3 * t - 0.2 : 0.0);
        if (dim == 3) pts.push_back(slant ? -0.7 * t + 0.1 : 0.0);
      }
      std::sort(order.begin(), order.end());
      const auto all = all_simplices(tdageom::delaunay_cech_filtration(pts, dim));
      std::set<Key> expect;
      for (int i = 0; i < n; ++i) expect.insert({i});
      for (int i = 0; i + 1 < n; ++i) {
        Key e = {order[i].second, order[i + 1].second};
        std::sort(e.begin(), e.end());
        expect.insert(e);
      }
      std::set<Key> got;
      for (const auto& kv : all) got.insert(kv.first);
      CHECK(got == expect);
    }
  }
  // coplanar in 3D, tilted: triangles and no tetrahedra, a disk
  {
    std::mt19937_64 rng(41);
    std::uniform_real_distribution<double> u(0, 1);
    std::vector<double> pts;
    for (int i = 0; i < 60; ++i) {
      const double a = u(rng), b = u(rng);
      pts.insert(pts.end(), {a, b, 0.3 * a - 0.2 * b + 0.5});
    }
    const auto dc = tdageom::delaunay_cech_filtration(pts, 3);
    CHECK(dc.filtration.dimension == 2);
    CHECK(euler(all_simplices(dc)) == 1);
  }
  // all points equal: one vertex, the first
  {
    std::vector<double> pts;
    for (int i = 0; i < 7; ++i) pts.insert(pts.end(), {0.25, -3.0});
    const auto all = all_simplices(tdageom::delaunay_cech_filtration(pts, 2));
    CHECK(all.size() == 1);
    CHECK(all.count(Key{0}) == 1);
  }
  // one point
  {
    const auto all = all_simplices(tdageom::delaunay_cech_filtration({1.0, 2.0, 3.0}, 3));
    CHECK(all.size() == 1);
  }
}

//---------------------------------------------------------------------------
// D2, D3: the same simplices and the same value bits as the full Čech builder
//---------------------------------------------------------------------------

namespace {

struct Agreement {
  std::size_t del_kept = 0, full = 0, value_mismatch = 0, missing_in_full = 0,
              full_delaunay_dropped = 0;
};

Agreement compare_with_full(const std::vector<double>& pts, int dim, double r, int k) {
  Agreement a;
  const auto del = as_map(tdageom::delaunay_cech_complex(pts, dim, r, k));
  const auto full = as_map(tdageom::cech_complex(pts, dim, r, k));
  const auto every = all_simplices(tdageom::delaunay_cech_filtration(pts, dim));
  a.del_kept = del.size();
  a.full = full.size();
  for (const auto& kv : del) {
    const auto it = full.find(kv.first);
    if (it == full.end()) {
      ++a.missing_in_full;
    } else if (!(it->second == kv.second)) {
      ++a.value_mismatch;
    }
  }
  // a Delaunay simplex the full complex keeps (within the dimension cap) must
  // be kept here too
  for (const auto& kv : full) {
    if (every.count(kv.first) && !del.count(kv.first)) ++a.full_delaunay_dropped;
  }
  return a;
}

}  // namespace

TEST(values_are_the_full_cech_values_bit_for_bit) {
  std::size_t checked = 0;
  for (int dim = 1; dim <= 3; ++dim) {
    const int n = dim == 1 ? 60 : dim == 2 ? 70 : 40;
    const std::vector<double> radii = dim == 3 ? std::vector<double>{0.12, 0.25, 0.4}
                                               : std::vector<double>{0.05, 0.12, 0.3};
    for (std::uint64_t seed = 1; seed <= 5; ++seed) {
      const auto pts = cloud(n, dim, 1000 * dim + seed);
      for (const double r : radii) {
        for (int k = 1; k <= dim + 1; ++k) {
          const Agreement a = compare_with_full(pts, dim, r, k);
          if (a.value_mismatch || a.missing_in_full || a.full_delaunay_dropped) {
            std::printf("  dim %d seed %llu r %g k %d: %zu value mismatches, %zu not in the full complex, %zu Delaunay simplices of the full complex dropped (of %zu)\n",
                        dim, (unsigned long long)seed, r, k, a.value_mismatch, a.missing_in_full,
                        a.full_delaunay_dropped, a.del_kept);
          }
          CHECK(a.value_mismatch == 0);
          CHECK(a.missing_in_full == 0);
          CHECK(a.full_delaunay_dropped == 0);
          checked += a.del_kept;
        }
      }
    }
  }
  std::printf("  %zu Delaunay–Čech simplices compared bit for bit\n", checked);
}

TEST(values_are_the_full_cech_values_on_lattices_and_duplicates) {
  // Exact ties: integer and dyadic lattices, BCC, repeated points.
  std::vector<std::pair<std::string, std::pair<std::vector<double>, int>>> inputs;
  {
    std::vector<double> g2, g3, bcc, dyadic;
    for (int i = 0; i < 7; ++i)
      for (int j = 0; j < 7; ++j) g2.insert(g2.end(), {double(i), double(j)});
    for (int i = 0; i < 4; ++i)
      for (int j = 0; j < 4; ++j)
        for (int l = 0; l < 4; ++l) g3.insert(g3.end(), {double(i), double(j), double(l)});
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        for (int l = 0; l < 3; ++l) {
          bcc.insert(bcc.end(), {double(i), double(j), double(l)});
          bcc.insert(bcc.end(), {i + 0.5, j + 0.5, l + 0.5});
        }
    for (int i = 0; i < 8; ++i)
      for (int j = 0; j < 8; ++j) dyadic.insert(dyadic.end(), {0.125 * i, 0.125 * j - 3});
    inputs.push_back({"integer grid 7x7", {g2, 2}});
    inputs.push_back({"integer grid 4^3", {g3, 3}});
    inputs.push_back({"BCC 3^3", {bcc, 3}});
    inputs.push_back({"dyadic grid 8x8", {dyadic, 2}});
    std::vector<double> dup = cloud(40, 3, 77);
    for (int i = 0; i < 40; i += 4) dup.insert(dup.end(), dup.begin() + 3 * i, dup.begin() + 3 * i + 3);
    inputs.push_back({"40 points + 10 copies", {dup, 3}});
  }
  for (const auto& in : inputs) {
    const auto& pts = in.second.first;
    const int dim = in.second.second;
    for (const double r : {0.4, 0.75, 1.3}) {
      const double scale = in.first.rfind("dyadic", 0) == 0 ? 0.125 : in.first.rfind("40", 0) == 0 ? 0.25 : 1.0;
      const Agreement a = compare_with_full(pts, dim, r * scale, dim);
      if (a.value_mismatch || a.missing_in_full) {
        std::printf("  %s r %g: %zu value mismatches, %zu not in the full complex (of %zu)\n",
                    in.first.c_str(), r * scale, a.value_mismatch, a.missing_in_full, a.del_kept);
      }
      CHECK(a.value_mismatch == 0);
      CHECK(a.missing_in_full == 0);
    }
  }
}

//---------------------------------------------------------------------------
// D4: the cutoff
//---------------------------------------------------------------------------

TEST(cutoff_is_a_closed_value_filter_with_a_dimension_cap) {
  for (int dim = 2; dim <= 3; ++dim) {
    const auto pts = cloud(dim == 2 ? 120 : 60, dim, 500 + dim);
    const auto every = all_simplices(tdageom::delaunay_cech_filtration(pts, dim));
    for (const double r : {0.03, 0.1, 0.2, 0.5, kInf}) {
      for (int k = 0; k <= 4; ++k) {
        const auto kept = as_map(tdageom::delaunay_cech_complex(pts, dim, r, k));
        std::size_t expected = 0;
        for (const auto& kv : every) {
          if (int(kv.first.size()) - 1 <= k && kv.second <= r) ++expected;
        }
        CHECK(kept.size() == expected);
        for (const auto& kv : kept) {
          CHECK(kv.second <= r);
          CHECK(int(kv.first.size()) - 1 <= k);
          CHECK(every.count(kv.first) == 1 && every.at(kv.first) == kv.second);
          if (kv.first.size() > 1) {
            for (std::size_t skip = 0; skip < kv.first.size(); ++skip) {
              Key f;
              for (std::size_t j = 0; j < kv.first.size(); ++j)
                if (j != skip) f.push_back(kv.first[j]);
              CHECK(kept.count(f) == 1);
            }
          }
        }
        if (r == kInf && k >= dim) CHECK(kept.size() == every.size());
      }
    }
  }
}

//---------------------------------------------------------------------------
// D5: a filtration, and no repair needed in general position
//---------------------------------------------------------------------------

namespace {

std::size_t inversions(const std::map<Key, double>& m) {
  std::size_t bad = 0;
  for (const auto& kv : m) {
    if (kv.first.size() < 2) continue;
    for (std::size_t skip = 0; skip < kv.first.size(); ++skip) {
      Key f;
      for (std::size_t j = 0; j < kv.first.size(); ++j)
        if (j != skip) f.push_back(kv.first[j]);
      const auto it = m.find(f);
      if (it != m.end() && it->second > kv.second) ++bad;
    }
  }
  return bad;
}

}  // namespace

TEST(output_is_a_filtration_and_general_position_needs_no_repair) {
  for (int dim = 2; dim <= 3; ++dim) {
    for (std::uint64_t seed = 1; seed <= 8; ++seed) {
      const auto pts = cloud(dim == 2 ? 300 : 150, dim, 9000 + 10 * dim + seed);
      const auto dc = tdageom::delaunay_cech_filtration(pts, dim);
      CHECK(dc.repairs == 0);
      CHECK(inversions(all_simplices(dc)) == 0);
      // the full Čech builder, same rule: no facet above a coface either
      const double r = dim == 2 ? 0.08 : 0.15;
      const auto full = as_map(tdageom::cech_complex(pts, dim, r, dim + 1));
      const std::size_t bad = inversions(full);
      if (bad) std::printf("  full Čech dim %d seed %llu: %zu inversions\n", dim, (unsigned long long)seed, bad);
      CHECK(bad == 0);
    }
  }
}

//---------------------------------------------------------------------------
// D6: the full Čech builder keeps its simplices; values move by rounding only
//---------------------------------------------------------------------------

TEST(full_cech_keeps_its_simplices_and_values_move_by_rounding_only) {
  double worst = 0;
  std::size_t moved = 0, total = 0;
  const auto run = [&](const std::vector<double>& pts, int dim, double r, int k) {
    const auto now = as_map(tdageom::cech_complex(pts, dim, r, k));
    std::map<Key, double> before;
    for (const auto& s : cech_reference::cech_complex(pts, dim, r, k)) {
      Key key = s.vertices;
      std::sort(key.begin(), key.end());
      before[key] = s.filtration;
    }
    CHECK(now.size() == before.size());
    for (const auto& kv : before) {
      const auto it = now.find(kv.first);
      CHECK(it != now.end());
      if (it == now.end()) continue;
      ++total;
      if (it->second != kv.second) {
        ++moved;
        worst = std::max(worst, std::fabs(it->second - kv.second) / std::max(kv.second, 1e-300));
      }
    }
  };
  for (const auto& c : cech_fixture_cases()) run(c.points, c.dim, c.max_radius, c.max_simplex_dim);
  for (int dim = 2; dim <= 4; ++dim) {
    for (std::uint64_t seed = 1; seed <= 4; ++seed) {
      run(cloud(dim == 4 ? 18 : 40, dim, 70 + 10 * dim + seed), dim, dim == 4 ? 0.6 : 0.3, dim);
    }
  }
  std::printf("  %zu of %zu values moved, by at most %.3g relatively\n", moved, total, worst);
  CHECK(worst <= 1e-13);
}

TEST(full_cech_messages_and_budget_are_unchanged) {
  CHECK_THROWS(tdageom::cech_complex({0, 0, 1, 1}, 0, 1.0, 2));
  CHECK_THROWS(tdageom::cech_complex({0, 0, 1}, 2, 1.0, 2));
  CHECK_THROWS(tdageom::cech_complex({0, 0, 1, 1}, 2, 0.0, 2));
  CHECK_THROWS(tdageom::cech_complex({0, 0, 1, 1}, 2, 1.0, -1));
  std::vector<double> dense = cloud(12, 3, 4444, 0.01);
  bool budget = false;
  try {
    tdageom::cech_complex(dense, 3, 1.0, 4, 50);
  } catch (const std::runtime_error& e) {
    budget = std::string(e.what()).find("simplex budget exceeded") != std::string::npos;
  }
  CHECK(budget);
}

//---------------------------------------------------------------------------
// D7: degenerate input
//---------------------------------------------------------------------------

TEST(duplicates_keep_one_vertex_the_smallest_index) {
  for (int dim = 1; dim <= 3; ++dim) {
    std::vector<double> pts = cloud(30, dim, 600 + dim);
    // copies of points 3, 7, 11, ... appended, and a copy of the last point
    // inserted before it
    std::vector<int> copy_of;
    for (int i = 3; i < 30; i += 4) {
      pts.insert(pts.end(), pts.begin() + std::ptrdiff_t(i) * dim, pts.begin() + std::ptrdiff_t(i + 1) * dim);
      copy_of.push_back(i);
    }
    const auto dc = tdageom::delaunay_cech_filtration(pts, dim);
    CHECK(dc.merged_points == copy_of.size());
    std::set<int> vertices;
    for (int v : dc.filtration.simplices[0]) vertices.insert(v);
    CHECK(vertices.size() == 30);
    CHECK(*vertices.rbegin() == 29);  // no copy (index >= 30) is a vertex
  }
}

TEST(duplicates_never_reach_geogram) {
  // The input that made Geogram's 3D walk run away natively (2 of 24 runs did
  // not finish in 60 s): 200 points plus 40 copies.
  for (std::uint64_t seed = 1; seed <= 4; ++seed) {
    std::vector<double> pts = cloud(200, 3, 4200 + seed);
    for (int i = 0; i < 40; ++i) pts.insert(pts.end(), pts.begin() + 3 * (5 * i), pts.begin() + 3 * (5 * i) + 3);
    const auto t0 = std::chrono::steady_clock::now();
    const auto dc = tdageom::delaunay_cech_filtration(pts, 3);
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    CHECK(dc.merged_points == 40);
    CHECK(seconds < 20.0);
  }
}

TEST(cospherical_lattices_triangulate) {
  // cocircular 2D grids, cubic and BCC lattices, points on a circle and on a
  // sphere: a triangulation of the convex hull (Euler characteristic 1)
  std::vector<std::pair<std::vector<double>, int>> inputs;
  std::vector<double> g2, g3, circle, sphere;
  for (int i = 0; i < 12; ++i)
    for (int j = 0; j < 12; ++j) g2.insert(g2.end(), {0.1 * i, 0.1 * j});
  for (int i = 0; i < 5; ++i)
    for (int j = 0; j < 5; ++j)
      for (int l = 0; l < 5; ++l) g3.insert(g3.end(), {double(i), double(j), double(l)});
  for (int i = 0; i < 24; ++i) circle.insert(circle.end(), {std::cos(i * kPi / 12), std::sin(i * kPi / 12)});
  for (int i = 0; i < 8; ++i) sphere.insert(sphere.end(), {i & 1 ? 1.0 : -1.0, i & 2 ? 1.0 : -1.0, i & 4 ? 1.0 : -1.0});
  for (int a = -1; a <= 1; a += 2)
    for (int ax = 0; ax < 3; ++ax) {
      double p[3] = {0, 0, 0};
      p[ax] = a * std::sqrt(3.0);
      sphere.insert(sphere.end(), {p[0], p[1], p[2]});
    }
  inputs.push_back({g2, 2});
  inputs.push_back({g3, 3});
  inputs.push_back({circle, 2});
  inputs.push_back({sphere, 3});
  for (const auto& in : inputs) {
    const auto all = all_simplices(tdageom::delaunay_cech_filtration(in.first, in.second));
    CHECK(euler(all) == 1);
    std::size_t vertices = 0;
    for (const auto& kv : all) vertices += kv.first.size() == 1;
    CHECK(vertices == in.first.size() / std::size_t(in.second));
  }
}

//---------------------------------------------------------------------------
// D8: two calls give the same complex
//---------------------------------------------------------------------------

TEST(two_calls_give_the_same_complex) {
  std::vector<std::pair<std::vector<double>, int>> inputs;
  for (const int k : {4, 9, 12}) {
    std::vector<double> g;
    for (int i = 0; i < k; ++i)
      for (int j = 0; j < k; ++j) g.insert(g.end(), {double(i), double(j)});
    inputs.push_back({g, 2});
  }
  {
    std::vector<double> g;
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j)
        for (int l = 0; l < 5; ++l) g.insert(g.end(), {0.1 * i, 0.1 * j, 0.1 * l});
    inputs.push_back({g, 3});
  }
  {
    std::vector<double> d = cloud(60, 3, 818);
    for (int i = 0; i < 12; ++i) d.insert(d.end(), d.begin() + 3 * i, d.begin() + 3 * i + 3);
    inputs.push_back({d, 3});
  }
  for (const auto& in : inputs) {
    const auto first = tdageom::delaunay_cech_filtration(in.first, in.second);
    for (int call = 0; call < 10; ++call) {
      const auto again = tdageom::delaunay_cech_filtration(in.first, in.second);
      bool same = again.filtration.dimension == first.filtration.dimension;
      for (int d = 0; same && d <= first.filtration.dimension; ++d) {
        same = again.filtration.simplices[d] == first.filtration.simplices[d] &&
               again.filtration.values[d] == first.filtration.values[d];
      }
      CHECK(same);
    }
  }
}

//---------------------------------------------------------------------------
// D9: translation and scale
//---------------------------------------------------------------------------

TEST(translation_and_scale_keep_the_complex) {
  for (int dim = 2; dim <= 3; ++dim) {
    const auto base = cloud(80, dim, 3300 + dim);
    std::set<Key> ref;
    for (const auto& kv : all_simplices(tdageom::delaunay_cech_filtration(base, dim))) ref.insert(kv.first);
    for (const auto& [scale, offset] : std::vector<std::pair<double, double>>{{1.0, 1e6}, {1e-6, 0.0}, {1e-3, -1e5}}) {
      std::vector<double> moved(base);
      for (auto& x : moved) x = offset + scale * x;
      const auto dc = tdageom::delaunay_cech_filtration(moved, dim);
      std::set<Key> got;
      bool finite = true;
      for (const auto& kv : all_simplices(dc)) {
        got.insert(kv.first);
        finite = finite && std::isfinite(kv.second);
      }
      CHECK(got == ref);
      CHECK(finite);
    }
  }
}

//---------------------------------------------------------------------------
// D10: validation
//---------------------------------------------------------------------------

TEST(invalid_input_is_refused) {
  CHECK_THROWS(tdageom::delaunay_cech_filtration({0, 0, 0, 0}, 4));
  CHECK_THROWS(tdageom::delaunay_cech_filtration({0, 0, 1, 1}, 0));
  CHECK_THROWS(tdageom::delaunay_cech_filtration({0, 0, 1}, 2));
  CHECK_THROWS(tdageom::delaunay_cech_filtration({}, 2));
  CHECK_THROWS(tdageom::delaunay_cech_filtration({0, std::nan(""), 1, 1}, 2));
  CHECK_THROWS(tdageom::delaunay_cech_filtration({0, 0, kInf, 1}, 2));
  CHECK_THROWS(tdageom::delaunay_cech_complex({0, 0, 1, 1}, 2, 0.0, 2));
  CHECK_THROWS(tdageom::delaunay_cech_complex({0, 0, 1, 1}, 2, -1.0, 2));
  CHECK_THROWS(tdageom::delaunay_cech_complex({0, 0, 1, 1}, 2, std::nan(""), 2));
  CHECK_THROWS(tdageom::delaunay_cech_complex({0, 0, 1, 1}, 2, 1.0, -1));
}
