// Native tests for clean-room volume-optimal cycles (merge-tree path).
// Experimental API — Obayashi 2018 §5 / arXiv:1712.05103. No HomCloud code.
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include "../../src/geom/volume_optimal_cycle.hpp"
#include "tdd.hpp"

using tdageom::VolumeOptimalCycleResult;
using tdageom::compute_volume_optimal_cycle_merge_tree;
using tdageom::compute_volume_optimal_cycles_merge_tree;

TEST(triangle_cavity_r2_has_one_h1_cycle) {
  // Single triangle in R^2: last edge births H1, triangle kills it.
  std::vector<std::vector<int>> simplices = {
      {0}, {1}, {2},
      {0, 1}, {1, 2}, {0, 2},
      {0, 1, 2},
  };
  std::vector<double> filt = {0, 0, 0, 1, 1, 2, 3};

  const auto all =
      compute_volume_optimal_cycles_merge_tree(simplices, filt, /*ambient=*/2);
  CHECK(all.size() == 1);
  CHECK(all[0].dimension == 1);
  CHECK_CLOSE(all[0].birth, 2.0, 1e-12);
  CHECK_CLOSE(all[0].death, 3.0, 1e-12);
  CHECK(all[0].found);
  CHECK(all[0].method == "merge_tree");
  CHECK(all[0].volume_simplices.size() == 1);
  CHECK(all[0].cycle_vertices == (std::vector<int>{0, 1, 2}));
  CHECK(all[0].cycle_simplices.size() == 3);

  auto one = compute_volume_optimal_cycle_merge_tree(
      simplices, filt, 2, /*birth=*/2.0, /*death=*/3.0);
  CHECK(one.found);
  CHECK(one.cycle_vertices == (std::vector<int>{0, 1, 2}));
}

TEST(square_two_triangles_returns_nonempty_cycle_vertices) {
  std::vector<std::vector<int>> simplices = {
      {0}, {1}, {2}, {3},
      {0, 1}, {1, 2}, {2, 3}, {3, 0},
      {0, 2},
      {0, 1, 2},
      {0, 2, 3},
  };
  std::vector<double> filt = {
      0, 0, 0, 0,
      1, 1, 1, 1,
      1.5,
      2.0,
      3.0,
  };

  const auto all =
      compute_volume_optimal_cycles_merge_tree(simplices, filt, 2);
  CHECK(all.size() == 2);
  for (const auto& r : all) {
    CHECK(r.dimension == 1);
    CHECK(r.found);
    CHECK(!r.cycle_vertices.empty());
    CHECK(!r.volume_simplices.empty());
    CHECK(r.death >= r.birth);
  }

  // Matches HomCloud oracle fixtures for this abstract filtration.
  bool saw_small = false;
  bool saw_large = false;
  for (const auto& r : all) {
    if (std::fabs(r.birth - 1.5) < 1e-12 && std::fabs(r.death - 2.0) < 1e-12) {
      CHECK(r.cycle_vertices == (std::vector<int>{0, 1, 2}));
      saw_small = true;
    }
    if (std::fabs(r.birth - 1.0) < 1e-12 && std::fabs(r.death - 3.0) < 1e-12) {
      CHECK(r.cycle_vertices == (std::vector<int>{0, 1, 2, 3}));
      saw_large = true;
    }
  }
  CHECK(saw_small && saw_large);
}

TEST(tetrahedron_cavity_r3_has_one_h2_cycle) {
  std::vector<std::vector<int>> simplices = {
      {0}, {1}, {2}, {3},
      {0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3},
      {0, 1, 2}, {0, 1, 3}, {0, 2, 3}, {1, 2, 3},
      {0, 1, 2, 3},
  };
  std::vector<double> filt = {
      0, 0, 0, 0,
      1, 1, 1, 1, 1, 1,
      2, 2, 2, 3,
      4,
  };

  const auto all =
      compute_volume_optimal_cycles_merge_tree(simplices, filt, 3);
  CHECK(all.size() == 1);
  CHECK(all[0].dimension == 2);
  CHECK_CLOSE(all[0].birth, 3.0, 1e-12);
  CHECK_CLOSE(all[0].death, 4.0, 1e-12);
  CHECK(all[0].cycle_vertices == (std::vector<int>{0, 1, 2, 3}));
  CHECK(all[0].volume_simplices.size() == 1);
  CHECK(all[0].cycle_simplices.size() == 4);
}

TEST(empty_filtration_returns_no_pairs) {
  std::vector<std::vector<int>> simplices;
  std::vector<double> filt;
  const auto all =
      compute_volume_optimal_cycles_merge_tree(simplices, filt, 2);
  CHECK(all.empty());
}

TEST(no_n_simplices_returns_no_pairs) {
  // Only edges — no 2-simplices in R^2, so merge-tree has nothing to do.
  std::vector<std::vector<int>> simplices = {{0}, {1}, {2}, {0, 1}, {1, 2}, {0, 2}};
  std::vector<double> filt = {0, 0, 0, 1, 1, 1};
  const auto all =
      compute_volume_optimal_cycles_merge_tree(simplices, filt, 2);
  CHECK(all.empty());
}

TEST(missing_pair_reports_not_found) {
  std::vector<std::vector<int>> simplices = {{0}, {1}, {0, 1}};
  std::vector<double> filt = {0, 0, 1};
  auto r = compute_volume_optimal_cycle_merge_tree(
      simplices, filt, 2, /*birth=*/0.0, /*death=*/1.0);
  CHECK(!r.found);
  CHECK(r.cycle_vertices.empty());
  CHECK(r.method == "merge_tree");
}

TEST(tolerance_matches_nearby_birth_death) {
  std::vector<std::vector<int>> simplices = {
      {0}, {1}, {2}, {0, 1}, {1, 2}, {0, 2}, {0, 1, 2}};
  std::vector<double> filt = {0, 0, 0, 1, 1, 2, 3};
  auto exact = compute_volume_optimal_cycle_merge_tree(
      simplices, filt, 2, 2.0, 3.0, /*tol=*/1e-9);
  CHECK(exact.found);
  auto near = compute_volume_optimal_cycle_merge_tree(
      simplices, filt, 2, 2.0 + 5e-10, 3.0 - 5e-10, /*tol=*/1e-9);
  CHECK(near.found);
  CHECK(near.cycle_vertices == exact.cycle_vertices);
  auto miss = compute_volume_optimal_cycle_merge_tree(
      simplices, filt, 2, 2.0 + 1e-6, 3.0, /*tol=*/1e-9);
  CHECK(!miss.found);
}

TEST(rejects_infinite_death_target) {
  std::vector<std::vector<int>> simplices = {
      {0}, {1}, {2}, {0, 1}, {1, 2}, {0, 2}, {0, 1, 2}};
  std::vector<double> filt = {0, 0, 0, 1, 1, 2, 3};
  CHECK_THROWS(compute_volume_optimal_cycle_merge_tree(
      simplices, filt, 2, 2.0, std::numeric_limits<double>::infinity()));
}

TEST(rejects_death_before_birth) {
  std::vector<std::vector<int>> simplices = {
      {0}, {1}, {2}, {0, 1}, {1, 2}, {0, 2}, {0, 1, 2}};
  std::vector<double> filt = {0, 0, 0, 1, 1, 2, 3};
  CHECK_THROWS(compute_volume_optimal_cycle_merge_tree(
      simplices, filt, 2, 3.0, 2.0));
}

TEST(rejects_bad_ambient_dim) {
  std::vector<std::vector<int>> simplices = {{0}, {1}, {0, 1}};
  std::vector<double> filt = {0, 0, 1};
  CHECK_THROWS(compute_volume_optimal_cycles_merge_tree(simplices, filt, 0));
  CHECK_THROWS(compute_volume_optimal_cycles_merge_tree(simplices, filt, -1));
}

TEST(rejects_size_mismatch_and_empty_simplex) {
  std::vector<std::vector<int>> a = {{0}, {1}};
  std::vector<double> fa = {0};
  CHECK_THROWS(compute_volume_optimal_cycles_merge_tree(a, fa, 1));

  std::vector<std::vector<int>> b = {{}, {0}};
  std::vector<double> fb = {0, 0};
  CHECK_THROWS(compute_volume_optimal_cycles_merge_tree(b, fb, 1));
}

TEST(rejects_duplicate_vertices_and_nonfinite_filtration) {
  std::vector<std::vector<int>> dups = {{0}, {0, 0}};
  std::vector<double> fd = {0, 1};
  CHECK_THROWS(compute_volume_optimal_cycles_merge_tree(dups, fd, 1));

  std::vector<std::vector<int>> ok = {{0}, {1}};
  std::vector<double> nanf = {0, std::numeric_limits<double>::quiet_NaN()};
  CHECK_THROWS(compute_volume_optimal_cycles_merge_tree(ok, nanf, 1));
}
