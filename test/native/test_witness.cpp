// TDD tests for src/geom/witness_complex.hpp — permissive (CGAL-free)
// Euclidean weak witness complex.
//
// The oracle is witness_fixture.hpp, generated from the CGAL-backed WASM build
// by gen_witness_fixture.mjs: identical simplices, filtrations within 1e-9.
// The fixture drives the same entry point the WASM bindings call
// (euclidean_weak_witness_complex), so landmark selection is exercised too,
// except where the farthest-point sampling meets an exact tie: since
// 2026-10-05 a tie goes to the smallest index (src/geom/sampling.hpp, from the
// definition), while the CGAL-backed build broke it by GUDHI's slot order.
// Three fixtures meet such a tie (grid2d_25_l9_a1_d2: the same nine grid
// points in another order; duplicate_points_10: a coincident copy of a point;
// three_points: the same points in another order). On those the enumeration
// is checked on the recorded build's landmarks (reproduced by the frozen
// pre-rewrite sampler, witness_reference.hpp), and the complex on our
// landmarks is checked to be the recorded one relabeled (landmark positions
// matched by coordinates); test_sampling.cpp checks the sampler itself.
#include "tdd.hpp"

#include "../../src/geom/witness_complex.hpp"
#include "witness_fixture.hpp"
#include "witness_reference.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <set>
#include <vector>

using tdageom::WitnessSimplex;
using tdageom::euclidean_weak_witness_complex;
using tdageom::weak_witness_complex_from_table;

namespace {

// Sort (dim, lex) to match the fixture ordering.
void normalize(std::vector<WitnessSimplex>& simplices) {
  for (auto& s : simplices) std::sort(s.vertices.begin(), s.vertices.end());
  std::sort(simplices.begin(), simplices.end(),
            [](const WitnessSimplex& a, const WitnessSimplex& b) {
              if (a.vertices.size() != b.vertices.size())
                return a.vertices.size() < b.vertices.size();
              return a.vertices < b.vertices;
            });
}

struct Rng {
  std::uint64_t s = 271828183ull;
  double next() {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return static_cast<double>(static_cast<std::int64_t>(s)) /
           static_cast<double>(INT64_MAX);
  }
};

}  // namespace

TEST(witness_matches_cgal_oracle_fixture) {
  int on_recorded_landmarks = 0;
  for (const auto& c : witness_fixture_cases()) {
    // The landmarks the recorded build chose (GUDHI's tie rule), and ours.
    const auto recorded = witness_reference::choose_n_farthest_points(
        c.points, c.dim, std::size_t(c.num_landmarks), 0);
    const auto ours = tdageom::choose_n_farthest_points(c.points, c.dim, std::size_t(c.num_landmarks), 0);
    std::vector<WitnessSimplex> got;
    if (ours == recorded) {
      got = euclidean_weak_witness_complex(c.points, c.dim, c.num_landmarks, c.max_alpha_square,
                                           c.max_simplex_dimension);
    } else {
      ++on_recorded_landmarks;
      got = weak_witness_complex_from_table(tdageom::nearest_landmark_table(c.points, c.dim, recorded),
                                            c.max_alpha_square, c.max_simplex_dimension);
      // Our landmarks are the recorded ones up to coincident points: relabel
      // our complex through the coordinate match and expect the recording.
      const auto coords = [&](int i) {
        return std::vector<double>(c.points.begin() + std::ptrdiff_t(i) * c.dim,
                                   c.points.begin() + std::ptrdiff_t(i + 1) * c.dim);
      };
      std::vector<int> to_recorded(ours.size(), -1);
      std::vector<char> taken(recorded.size(), 0);
      for (std::size_t i = 0; i < ours.size(); ++i) {
        for (std::size_t j = 0; j < recorded.size(); ++j) {
          if (!taken[j] && coords(ours[i]) == coords(recorded[j])) {
            to_recorded[i] = int(j);
            taken[j] = 1;
            break;
          }
        }
        CHECK(to_recorded[i] >= 0);
      }
      auto relabeled = euclidean_weak_witness_complex(c.points, c.dim, c.num_landmarks,
                                                      c.max_alpha_square, c.max_simplex_dimension);
      for (auto& s : relabeled)
        for (auto& v : s.vertices) v = to_recorded[std::size_t(v)];
      normalize(relabeled);
      CHECK(relabeled.size() == c.simplices.size());
      for (std::size_t i = 0; i < relabeled.size() && i < c.simplices.size(); ++i) {
        CHECK(relabeled[i].vertices == c.simplices[i]);
        CHECK_CLOSE(relabeled[i].filtration, c.filtrations[i], 1e-9);
      }
    }
    normalize(got);

    if (got.size() != c.simplices.size()) {
      std::printf("  [%s] simplex count %zu, expected %zu\n", c.name.c_str(),
                  got.size(), c.simplices.size());
      CHECK(got.size() == c.simplices.size());
      continue;
    }
    for (std::size_t i = 0; i < got.size(); ++i) {
      if (got[i].vertices != c.simplices[i]) {
        std::printf("  [%s] simplex %zu differs\n", c.name.c_str(), i);
        CHECK(got[i].vertices == c.simplices[i]);
        continue;
      }
      if (!(std::fabs(got[i].filtration - c.filtrations[i]) <= 1e-9)) {
        std::printf("  [%s] simplex %zu filtration %.17g, expected %.17g\n",
                    c.name.c_str(), i, got[i].filtration, c.filtrations[i]);
      }
      CHECK_CLOSE(got[i].filtration, c.filtrations[i], 1e-9);
    }
  }
  // Exactly the three exact-tie fixtures take other landmarks now.
  CHECK(on_recorded_landmarks == 3);
}

TEST(witness_filtration_is_monotone) {
  // Every facet's filtration <= its coface's filtration. GUDHI guarantees
  // this through all_faces_in; if the transcription dropped the facet-max
  // step the property breaks.
  for (const auto& c : witness_fixture_cases()) {
    auto got = euclidean_weak_witness_complex(
        c.points, c.dim, c.num_landmarks, c.max_alpha_square,
        c.max_simplex_dimension);
    normalize(got);
    std::map<std::vector<int>, double> value;
    for (const auto& s : got) value[s.vertices] = s.filtration;
    for (const auto& s : got) {
      if (s.vertices.size() < 2) continue;
      for (std::size_t skip = 0; skip < s.vertices.size(); ++skip) {
        std::vector<int> facet;
        for (std::size_t i = 0; i < s.vertices.size(); ++i) {
          if (i != skip) facet.push_back(s.vertices[i]);
        }
        const auto it = value.find(facet);
        CHECK(it != value.end());
        if (it != value.end()) CHECK(it->second <= s.filtration + 1e-12);
      }
    }
  }
}

TEST(witness_complex_is_closed_under_faces) {
  for (const auto& c : witness_fixture_cases()) {
    auto got = euclidean_weak_witness_complex(
        c.points, c.dim, c.num_landmarks, c.max_alpha_square,
        c.max_simplex_dimension);
    std::set<std::vector<int>> present;
    for (auto& s : got) {
      std::sort(s.vertices.begin(), s.vertices.end());
      present.insert(s.vertices);
    }
    for (const auto& s : present) {
      for (std::size_t skip = 0; skip < s.size(); ++skip) {
        if (s.size() == 1) continue;
        std::vector<int> facet;
        for (std::size_t i = 0; i < s.size(); ++i) {
          if (i != skip) facet.push_back(s[i]);
        }
        CHECK(present.count(facet) == 1);
      }
    }
  }
}

TEST(witness_respects_max_simplex_dimension) {
  Rng rng;
  std::vector<double> pts;
  for (int i = 0; i < 120; ++i) pts.push_back(rng.next() * 3);
  for (int d = 0; d <= 4; ++d) {
    const auto got =
        euclidean_weak_witness_complex(pts, 3, 10, 2.0, d);
    for (const auto& s : got) {
      CHECK(static_cast<int>(s.vertices.size()) <= d + 1);
    }
  }
}

TEST(witness_vertex_ids_are_landmark_positions) {
  Rng rng;
  std::vector<double> pts;
  for (int i = 0; i < 90; ++i) pts.push_back(rng.next() * 3);
  const int num_landmarks = 7;
  const auto got = euclidean_weak_witness_complex(pts, 3, num_landmarks, 1.0, 2);
  for (const auto& s : got) {
    for (const int v : s.vertices) {
      CHECK(v >= 0 && v < num_landmarks);
    }
  }
}

TEST(witness_deterministic) {
  Rng rng;
  std::vector<double> pts;
  for (int i = 0; i < 90; ++i) pts.push_back(rng.next() * 3);
  auto a = euclidean_weak_witness_complex(pts, 3, 8, 1.5, 3);
  auto b = euclidean_weak_witness_complex(pts, 3, 8, 1.5, 3);
  normalize(a);
  normalize(b);
  CHECK(a.size() == b.size());
  for (std::size_t i = 0; i < a.size() && i < b.size(); ++i) {
    CHECK(a[i].vertices == b[i].vertices);
    CHECK_CLOSE(a[i].filtration, b[i].filtration, 0.0);
  }
}

TEST(witness_alpha_zero_gives_zero_filtration) {
  // With no relaxation every witnessed simplex has filtration 0.
  Rng rng;
  std::vector<double> pts;
  for (int i = 0; i < 90; ++i) pts.push_back(rng.next() * 3);
  const auto got = euclidean_weak_witness_complex(pts, 3, 9, 0.0, 3);
  CHECK(!got.empty());
  for (const auto& s : got) CHECK_CLOSE(s.filtration, 0.0, 0.0);
}

TEST(witness_growing_alpha_grows_complex) {
  Rng rng;
  std::vector<double> pts;
  for (int i = 0; i < 150; ++i) pts.push_back(rng.next() * 3);
  std::size_t prev = 0;
  for (const double a2 : {0.0, 0.25, 1.0, 4.0, 16.0}) {
    const auto got = euclidean_weak_witness_complex(pts, 3, 10, a2, 3);
    CHECK(got.size() >= prev);
    prev = got.size();
  }
}

TEST(witness_landmark_count_clamped_to_points) {
  const std::vector<double> pts = {0, 0, 0,  1, 0, 0,  0, 1, 0};
  const auto got = euclidean_weak_witness_complex(pts, 3, 50, 4.0, 2);
  int max_v = -1;
  for (const auto& s : got) {
    for (const int v : s.vertices) max_v = std::max(max_v, v);
  }
  CHECK(max_v <= 2);
}

TEST(witness_validation_rejects_bad_input) {
  const std::vector<double> pts = {0, 0, 0, 1, 1, 1};
  CHECK_THROWS(euclidean_weak_witness_complex(pts, 0, 2, 1.0, 2));
  CHECK_THROWS(euclidean_weak_witness_complex(pts, -1, 2, 1.0, 2));
  CHECK_THROWS(euclidean_weak_witness_complex({0, 0, 0, 1, 1}, 3, 2, 1.0, 2));
  CHECK_THROWS(euclidean_weak_witness_complex(pts, 3, 0, 1.0, 2));
  CHECK_THROWS(euclidean_weak_witness_complex(pts, 3, 2, -1.0, 2));
  CHECK_THROWS(euclidean_weak_witness_complex(pts, 3, 2, 1.0, -1));
  CHECK_THROWS(euclidean_weak_witness_complex({}, 3, 2, 1.0, 2));
}

TEST(witness_empty_table_yields_empty_complex) {
  const std::vector<tdageom::detail_witness::LandmarkRow> table;
  const auto got = weak_witness_complex_from_table(table, 1.0, 2);
  CHECK(got.empty());
}

TEST(witness_single_landmark_yields_single_vertex) {
  const std::vector<double> pts = {0, 0, 0,  1, 0, 0,  0, 1, 0,  0, 0, 1};
  const auto got = euclidean_weak_witness_complex(pts, 3, 1, 4.0, 2);
  CHECK(got.size() == 1);
  if (got.size() == 1) {
    CHECK(got[0].vertices == std::vector<int>{0});
    CHECK_CLOSE(got[0].filtration, 0.0, 0.0);
  }
}
