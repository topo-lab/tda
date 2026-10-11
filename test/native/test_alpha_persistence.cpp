// The C++ reducer (twist_persistence.hpp, here as the oracle of its Rust
// port, rust/tda-core/src/persistence, which the module runs) and the documented
// order of the bulk alpha filtration, against GUDHI itself:
// Gudhi::Simplex_tree's simplices and
// Gudhi::persistent_cohomology::Persistent_cohomology, the code the fused
// path ran before. Needs GUDHI and Boost headers (run.sh finds them).
//
// Failure-list items (test/alpha_oracle.test.mjs): F13, F22-F27, plus the
// reducer's own contract (generic explicit boundary, order violations).
#include "tdd.hpp"

#include "../../src/geom/alpha_complex.hpp"
#include "twist_persistence.hpp"
#include "alpha_reference.hpp"

#include <gudhi/Persistent_cohomology.h>
#include <gudhi/Simplex_tree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {

using ST = Gudhi::Simplex_tree<>;
using PCoh = Gudhi::persistent_cohomology::Persistent_cohomology<
    ST, Gudhi::persistent_cohomology::Field_Zp>;
constexpr double kInf = std::numeric_limits<double>::infinity();

// What the wasm module returned before: GUDHI with persistence_dim_max, pairs
// listed by intervals_in_dimension(0..dimension) (persistencePairsOfTree).
std::vector<tdageom::DiagramPair> gudhi_pairs(ST& st, int field) {
  PCoh p(st, true);
  p.init_coefficients(field);
  p.compute_persistent_cohomology();
  std::vector<tdageom::DiagramPair> out;
  for (int d = 0; d <= st.dimension(); ++d)
    for (const auto& iv : p.intervals_in_dimension(d))
      out.push_back({d, std::get<0>(iv), std::get<1>(iv)});
  return out;
}

// The same diagram: in dimensions >= 1 the same pairs in the same order,
// every bit (the reducer and GUDHI pair the same index filtration and list
// those pairs alike); in dimension 0 the same multiset, -0 read as +0. Since
// 2026-10-05 dimension 0 is the elder rule in the reducer's documented order
// (finite pairs by death edge, essential classes by birth vertex), not
// GUDHI's union-find order, and on a tie between -0 and +0 the older of two
// equal values can be the other zero.
bool same_pairs(const std::vector<tdageom::DiagramPair>& a,
                const std::vector<tdageom::DiagramPair>& b, std::string& why) {
  if (a.size() != b.size()) {
    why = "pair counts " + std::to_string(a.size()) + " vs " + std::to_string(b.size());
    return false;
  }
  const auto zero = [](double x) { return x == 0 ? 0.0 : x; };
  std::vector<std::pair<double, double>> h0a, h0b;
  std::vector<tdageom::DiagramPair> ra, rb;
  for (const auto& p : a) {
    if (p.dimension == 0) h0a.push_back({zero(p.birth), zero(p.death)});
    else ra.push_back(p);
  }
  for (const auto& p : b) {
    if (p.dimension == 0) h0b.push_back({zero(p.birth), zero(p.death)});
    else rb.push_back(p);
  }
  std::sort(h0a.begin(), h0a.end());
  std::sort(h0b.begin(), h0b.end());
  if (h0a != h0b) {
    why = "H0 multisets differ (" + std::to_string(h0a.size()) + " vs " + std::to_string(h0b.size()) + " pairs)";
    return false;
  }
  if (ra.size() != rb.size()) {
    why = "pair counts above dimension 0: " + std::to_string(ra.size()) + " vs " + std::to_string(rb.size());
    return false;
  }
  // As multisets, value bits included: the documented order of the alpha
  // complex (value, dimension, lexicographic) is not the simplex tree's, so the pairs
  // of one dimension come in another order.
  const auto by_value = [](const tdageom::DiagramPair& x, const tdageom::DiagramPair& y) {
    if (x.dimension != y.dimension) return x.dimension < y.dimension;
    if (x.birth != y.birth) return x.birth < y.birth;
    return x.death < y.death;
  };
  std::sort(ra.begin(), ra.end(), by_value);
  std::sort(rb.begin(), rb.end(), by_value);
  for (std::size_t i = 0; i < ra.size(); ++i) {
    if (ra[i].dimension != rb[i].dimension || std::memcmp(&ra[i].birth, &rb[i].birth, sizeof(double)) != 0 ||
        std::memcmp(&ra[i].death, &rb[i].death, sizeof(double)) != 0) {
      why = "pair " + std::to_string(i) + " above dimension 0: (" + std::to_string(ra[i].dimension) + ", " +
            std::to_string(ra[i].birth) + ", " + std::to_string(ra[i].death) + ") vs (" +
            std::to_string(rb[i].dimension) + ", " + std::to_string(rb[i].birth) + ", " +
            std::to_string(rb[i].death) + ")";
      return false;
    }
  }
  return true;
}

// The tree the wasm module built for alpha before: fillSimplexTree over the
// old builder's output (faces first, insert_simplex).
ST reference_tree(const std::vector<double>& coords, double cut) {
  auto simplices = alpha_reference::weighted_alpha_complex_3d(coords, cut);
  std::stable_sort(simplices.begin(), simplices.end(), [](const auto& a, const auto& b) {
    return a.vertices.size() < b.vertices.size();
  });
  ST st;
  for (const auto& s : simplices) st.insert_simplex(s.vertices, s.filtration);
  return st;
}

// An explicit filtered boundary read off a simplex tree, in its filtration
// order, facets in the tree's boundary order.
tdageom::FilteredComplex explicit_complex(ST& st) {
  std::uint32_t k = 0;
  for (auto sh : st.filtration_simplex_range()) st.assign_key(sh, k++);
  tdageom::FilteredComplex cx;
  cx.facet_offsets.push_back(0);
  for (auto sh : st.filtration_simplex_range()) {
    cx.dimensions.push_back(std::uint8_t(st.dimension(sh)));
    cx.values.push_back(st.filtration(sh));
    for (auto b : st.boundary_simplex_range(sh)) cx.facets.push_back(std::uint32_t(st.key(b)));
    cx.facet_offsets.push_back(std::uint32_t(cx.facets.size()));
  }
  return cx;
}

std::vector<double> cube(int n, std::uint64_t seed, double wmax = 0, double scale = 1,
                         double offset = 0) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0, 1);
  std::vector<double> c;
  for (int i = 0; i < n; ++i) {
    const double x = offset + scale * u(rng), y = offset + scale * u(rng),
                 z = offset + scale * u(rng);
    c.insert(c.end(), {x, y, z, wmax * u(rng)});
  }
  return c;
}

struct AlphaInput {
  std::string name;
  std::vector<double> coords;
  std::vector<double> cuts;
};

std::vector<AlphaInput> alpha_inputs() {
  std::vector<AlphaInput> in;
  in.push_back({"one_point", {0, 0, 0, 0}, {kInf}});
  in.push_back({"coincident", {1, 1, 1, 0.1, 1, 1, 1, 0.3}, {kInf}});
  in.push_back({"collinear", {0, 0, 0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 5, 0, 0, 0.5}, {kInf, 0.3}});
  {
    std::vector<double> g;
    for (int x = 0; x < 6; ++x)
      for (int y = 0; y < 6; ++y) g.insert(g.end(), {double(x), double(y), 0, 0});
    in.push_back({"coplanar_grid", g, {kInf, 0.3, 0.5}});
  }
  in.push_back({"uniform_400", cube(400, 1), {kInf, 0.003, 1e-300}});
  in.push_back({"uniform_weighted_400", cube(400, 2, 0.002), {kInf, 0.004}});
  in.push_back({"hidden_heavy_400", cube(400, 3, 0.05), {kInf, 0.01}});
  {
    std::vector<double> g;
    for (int x = 0; x < 5; ++x)
      for (int y = 0; y < 5; ++y)
        for (int z = 0; z < 5; ++z) g.insert(g.end(), {double(x), double(y), double(z), 0});
    in.push_back({"cubic_5", g, {kInf, 0.3, 0.55, 0.8}});
    std::vector<double> f;
    for (int x = 0; x < 6; ++x)
      for (int y = 0; y < 6; ++y)
        for (int z = 0; z < 6; ++z)
          if ((x + y + z) % 2 == 0) f.insert(f.end(), {double(x), double(y), double(z), 0});
    in.push_back({"fcc_6", f, {kInf, 0.55}});
  }
  {
    auto a = cube(120, 4), b = cube(120, 5, 0, 1, 1000);
    a.insert(a.end(), b.begin(), b.end());
    in.push_back({"two_clusters", a, {kInf, 10}});
  }
  in.push_back({"huge_weights_inf", cube(30, 30, 1e200), {kInf}});
  in.push_back({"uniform_3000", cube(3000, 6), {kInf, 0.0015}});
  return in;
}

const int kFields[] = {2, 3, 5, 11};

}  // namespace

// F13: the bulk order holds GUDHI's simplices, values bits included, in the
// documented order (value, then dimension, then lexicographic on the
// increasing vertex lists), simplex for simplex.
TEST(alpha_order_is_the_documented_order_of_gudhis_simplices) {
  for (const auto& in : alpha_inputs()) {
    for (const double cut : in.cuts) {
      ST st = reference_tree(in.coords, cut);
      struct S {
        std::vector<int> asc;
        double value;
      };
      std::vector<S> theirs;
      for (auto sh : st.filtration_simplex_range()) {
        S s{{}, st.filtration(sh)};
        // The simplex tree lists a simplex's vertices decreasing.
        for (auto v : st.simplex_vertex_range(sh)) s.asc.insert(s.asc.begin(), int(v));
        theirs.push_back(std::move(s));
      }
      std::stable_sort(theirs.begin(), theirs.end(), [](const S& a, const S& b) {
        if (a.value != b.value) return a.value < b.value;
        if (a.asc.size() != b.asc.size()) return a.asc.size() < b.asc.size();
        return a.asc < b.asc;
      });
      const auto f = tdageom::weighted_alpha_filtration_3d(in.coords);
      const auto order = tdageom::filtration_order(f, cut);
      bool same = order.order.size() == theirs.size();
      std::size_t r = 0;
      for (; same && r < theirs.size(); ++r) {
        int d = 0;
        std::size_t i = 0;
        order.locate(order.order[r], d, i);
        std::vector<int> mine;
        for (std::size_t j = 0; j <= std::size_t(d); ++j)
          mine.push_back(f.simplices[d][i * (std::size_t(d) + 1) + j]);
        same = mine == theirs[r].asc && std::memcmp(&f.values[d][i], &theirs[r].value, sizeof(double)) == 0;
      }
      if (!same) std::printf("  %s (cut %g): order differs at %zu\n", in.name.c_str(), cut, r);
      CHECK(same);
    }
  }
}

// F22-F26: the reducer on the alpha view, every field, against GUDHI's
// cohomology on the tree the old path built: the same pairs, value bits
// included, as multisets.
TEST(alpha_pairs_match_gudhi_cohomology) {
  for (const auto& in : alpha_inputs()) {
    for (const double cut : in.cuts) {
      ST st = reference_tree(in.coords, cut);
      const auto f = tdageom::weighted_alpha_filtration_3d(in.coords);
      const auto order = tdageom::filtration_order(f, cut);
      const tdageom::AlphaOrderedView view(f, order);
      for (const int field : kFields) {
        std::string why;
        const bool same = same_pairs(tdageom::persistence_diagram(view, field),
                                     gudhi_pairs(st, field), why);
        if (!same) std::printf("  %s (cut %g, Z/%d): %s\n", in.name.c_str(), cut, field, why.c_str());
        CHECK(same);
      }
    }
  }
}

namespace {

// Minimal 6-vertex triangulation of the real projective plane: H1 = Z/2 over
// Z, so the Z/2 diagram has an H1 and an H2 bar the Z/3 diagram does not.
ST projective_plane(std::uint64_t seed) {
  const int tris[10][3] = {{0, 1, 2}, {0, 2, 3}, {0, 3, 4}, {0, 4, 5}, {0, 5, 1},
                           {1, 2, 4}, {2, 3, 5}, {3, 4, 1}, {4, 5, 2}, {5, 1, 3}};
  std::mt19937_64 rng(seed);
  std::uniform_int_distribution<int> u(0, 3);  // few distinct values: ties
  ST st;
  for (int v = 0; v < 6; ++v) st.insert_simplex({v}, double(u(rng)));
  for (int a = 0; a < 6; ++a)
    for (int b = a + 1; b < 6; ++b) {
      const double fa = st.filtration(st.find({a})), fb = st.filtration(st.find({b}));
      st.insert_simplex({a, b}, std::max({fa, fb, double(u(rng))}));
    }
  for (const auto& t : tris) {
    double f = double(u(rng));
    for (int i = 0; i < 3; ++i)
      for (int j = i + 1; j < 3; ++j)
        f = std::max(f, st.filtration(st.find({t[i], t[j]})));
    st.insert_simplex({t[0], t[1], t[2]}, f);
  }
  return st;
}

// A flag complex up to dimension `dim` over random points with distances
// rounded to a coarse grid (many equal values) and vertex values from a
// small set (ties in the H0 elder rule).
ST flag_complex(int n, int dim, double cutoff, std::uint64_t seed, bool vertex_values) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0, 1);
  std::uniform_int_distribution<int> small(0, 2);
  const std::size_t count = static_cast<std::size_t>(n);
  std::vector<std::array<double, 2>> p(count);
  for (auto& q : p) q = {u(rng), u(rng)};
  ST st;
  for (int v = 0; v < n; ++v)
    st.insert_simplex({v}, vertex_values ? 0.1 * small(rng) : 0.0);
  for (int a = 0; a < n; ++a)
    for (int b = a + 1; b < n; ++b) {
      const double dx = p[a][0] - p[b][0], dy = p[a][1] - p[b][1];
      const double dist = std::round(8 * std::sqrt(dx * dx + dy * dy)) / 8;
      const double f = std::max({dist, st.filtration(st.find({a})), st.filtration(st.find({b}))});
      if (f <= cutoff) st.insert_simplex({a, b}, f);
    }
  st.expansion(dim);
  return st;
}

}  // namespace

// The reducer is generic over an explicit filtered boundary (k-fold and Čech
// can use it later): same pairs and order as GUDHI on complexes that are not
// alpha complexes, torsion included.
TEST(explicit_complex_pairs_match_gudhi_cohomology) {
  std::vector<std::pair<std::string, ST>> complexes;
  for (std::uint64_t s = 1; s <= 6; ++s)
    complexes.emplace_back("rp2_" + std::to_string(s), projective_plane(s));
  complexes.emplace_back("flag_dim2_ties", flag_complex(40, 2, 0.6, 7, false));
  complexes.emplace_back("flag_dim3_vertex_values", flag_complex(30, 3, 0.5, 8, true));
  complexes.emplace_back("flag_disconnected", flag_complex(60, 2, 0.15, 9, true));
  complexes.emplace_back("flag_dim1_cycles", flag_complex(50, 1, 0.3, 10, true));
  {
    ST vertices_only;
    for (int v = 0; v < 12; ++v) vertices_only.insert_simplex({v}, double((v * 7) % 3));
    complexes.emplace_back("vertices_only", vertices_only);
  }
  {
    ST single;
    single.insert_simplex({3}, -0.0);
    complexes.emplace_back("single_vertex", single);
  }
  {  // a hollow tetrahedron next to a filled one: an essential H2 class
    ST st;
    st.insert_simplex_and_subfaces({0, 1, 2}, 1.0);
    st.insert_simplex_and_subfaces({0, 1, 3}, 1.0);
    st.insert_simplex_and_subfaces({0, 2, 3}, 2.0);
    st.insert_simplex_and_subfaces({1, 2, 3}, 2.0);
    st.insert_simplex_and_subfaces({4, 5, 6, 7}, 0.5);
    complexes.emplace_back("hollow_and_filled_tetrahedra", st);
  }
  for (auto& [name, st] : complexes) {
    for (const int field : kFields) {
      const auto want = gudhi_pairs(st, field);
      const auto cx = explicit_complex(st);
      std::string why;
      const bool same = same_pairs(tdageom::persistence_diagram(cx, field), want, why);
      if (!same) std::printf("  %s (Z/%d): %s\n", name.c_str(), field, why.c_str());
      CHECK(same);
    }
  }
  // The torsion case does what it is there to do: RP^2 has Betti numbers
  // 1, 1, 1 over Z/2 and 1, 0, 0 over Z/3, so the essential classes differ.
  ST rp2 = projective_plane(1);
  const auto cx = explicit_complex(rp2);
  const auto essential_dims = [](const std::vector<tdageom::DiagramPair>& pairs) {
    std::vector<int> dims;
    for (const auto& p : pairs)
      if (std::isinf(p.death)) dims.push_back(p.dimension);
    return dims;
  };
  CHECK(essential_dims(tdageom::persistence_diagram(cx, 2)) == std::vector<int>({0, 1, 2}));
  CHECK(essential_dims(tdageom::persistence_diagram(cx, 3)) == std::vector<int>({0}));
}

// F27: the coefficient field is any prime up to 2^31 - 1 (GUDHI's Field_Zp
// stops at 46337, where (p - 1) * p leaves a 32-bit int; Field multiplies in
// 64 bits); anything else is refused with the value in the message.
TEST(field_validation) {
  for (const int p : {0, 1, -3, 4, 9, 15, 46338, 2147483645}) {
    std::string got;
    try {
      tdageom::validate_coefficient_field(p);
    } catch (const std::invalid_argument& e) {
      got = e.what();
    }
    CHECK(got == "coefficient field must be a prime, got " + std::to_string(p));
  }
  for (const int p : {2, 3, 5, 11, 46337, 46349, 65537, 2147483647}) {
    bool threw = false;
    try {
      tdageom::validate_coefficient_field(p);
    } catch (const std::exception&) {
      threw = true;
    }
    CHECK(!threw);
  }
}

// The reducer's input contract: a facet that does not precede its coface is
// not a filtration, and is refused rather than reduced.
TEST(reducer_refuses_a_face_after_its_coface) {
  tdageom::FilteredComplex cx;
  cx.dimensions = {0, 1, 0};  // the edge lists vertex 2, which comes after it
  cx.values = {0, 1, 2};
  cx.facet_offsets = {0, 0, 2, 2};
  cx.facets = {0, 2};
  bool threw = false;
  try {
    tdageom::persistence_diagram(cx, 2);
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  CHECK(threw);
}

// Z/p arithmetic at the largest field GUDHI accepts.
TEST(largest_field_matches_gudhi) {
  ST st = projective_plane(3);
  const auto cx = explicit_complex(st);
  std::string why;
  const bool same = same_pairs(tdageom::persistence_diagram(cx, 46337), gudhi_pairs(st, 46337), why);
  if (!same) std::printf("  %s\n", why.c_str());
  CHECK(same);
}
