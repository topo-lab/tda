// Records rust/tda-core/tests/fixtures/alpha_native/gudhi_alpha.tsv: what
// GUDHI (Gudhi::Simplex_tree and Gudhi::persistent_cohomology with Field_Zp,
// header-only, the code the module's alpha path ran before 2026-10-05) gives
// on the inputs of test_alpha_persistence.cpp, so that its comparisons
// outlive test/native (rust/tda-core/tests/alpha_native_gudhi.rs regenerates
// the same inputs and requires the same digests of the shipped Rust).
//
//   order   the old builder's simplices (alpha_reference.hpp, the tree the
//           module built) in the documented order (value, dimension,
//           lexicographic), every value bit
//   pairs   GUDHI's cohomology pairs on that tree, Z/2, Z/3, Z/5, Z/11, as
//           test_alpha_persistence.cpp compares them: dimension 0 as a
//           multiset with -0 read as +0, higher dimensions as a multiset of
//           (dimension, birth, death) bits
//   complex the explicit filtered complexes of that test (RP^2 with random
//           ties, flag complexes with ties, vertices only, one vertex at -0,
//           a hollow and a filled tetrahedron) as dimensions, value bits and
//           facets in the tree's boundary order, and GUDHI's pairs over the
//           same fields (and Z/46337 on rp2_3)
//
// While recording, the native test's checks are made again (the C++ reducer
// twist_persistence.hpp and the C++ bulk order against GUDHI); the recorder
// stops on any difference.
//
// Build and run (from the repository root; needs GUDHI 3.x and Boost headers,
// as test/native/run.sh does):
//   cargo build --manifest-path rust/Cargo.toml -p tda-core-c --release --locked
//   clang++ -std=c++17 -O1 -ffp-contract=off -isystem /usr/local/include \
//     -isystem /opt/homebrew/include test/native/record_alpha_gudhi.cpp \
//     rust/target/release/libtda_core_c.a -o /tmp/record_alpha_gudhi
//   /tmp/record_alpha_gudhi > rust/tda-core/tests/fixtures/alpha_native/gudhi_alpha.tsv
#include "alpha_complex.hpp"
#include "alpha_reference.hpp"
#include "twist_persistence.hpp"

#include <gudhi/Persistent_cohomology.h>
#include <gudhi/Simplex_tree.h>

#include <algorithm>
#include <array>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {

using ST = Gudhi::Simplex_tree<>;
using PCoh = Gudhi::persistent_cohomology::Persistent_cohomology<ST, Gudhi::persistent_cohomology::Field_Zp>;
constexpr double kInf = std::numeric_limits<double>::infinity();

struct Fnv {
  std::uint64_t h = 0xcbf29ce484222325ull;
  void byte(unsigned char b) { h = (h ^ b) * 0x100000001b3ull; }
  void u64(std::uint64_t v) {
    for (int k = 0; k < 8; ++k) byte(static_cast<unsigned char>(v >> (8 * k)));
  }
  void f64(double x) {
    std::uint64_t u;
    std::memcpy(&u, &x, 8);
    if (std::isnan(x)) u = 0x7ff8000000000000ull;
    u64(u);
  }
};

std::uint64_t bits(double x) {
  std::uint64_t u;
  std::memcpy(&u, &x, 8);
  return u;
}

std::string hex(double x) {
  char buf[32];
  std::snprintf(buf, sizeof buf, "%016" PRIx64, bits(x));
  return buf;
}

[[noreturn]] void fail(const std::string& what) {
  std::fprintf(stderr, "record_alpha_gudhi: %s\n", what.c_str());
  std::exit(1);
}

std::vector<tdageom::DiagramPair> gudhi_pairs(ST& st, int field) {
  PCoh p(st, true);
  p.init_coefficients(field);
  p.compute_persistent_cohomology();
  std::vector<tdageom::DiagramPair> out;
  for (int d = 0; d <= st.dimension(); ++d)
    for (const auto& iv : p.intervals_in_dimension(d)) out.push_back({d, std::get<0>(iv), std::get<1>(iv)});
  return out;
}

/// The canonical form test_alpha_persistence.cpp compares: dimension 0 as
/// (birth, death) with -0 read as +0, sorted; higher dimensions as
/// (dimension, birth, death), sorted by value and then by bits (so that -0
/// and +0 have one place). Digest: the H0 count and pairs, then the rest.
std::uint64_t canonical_digest(const std::vector<tdageom::DiagramPair>& pairs, std::size_t& count) {
  const auto zero = [](double x) { return x == 0 ? 0.0 : x; };
  std::vector<std::pair<double, double>> h0;
  std::vector<std::tuple<int, double, double>> rest;
  for (const auto& p : pairs) {
    if (p.dimension == 0) h0.push_back({zero(p.birth), zero(p.death)});
    else rest.push_back({p.dimension, p.birth, p.death});
  }
  std::sort(h0.begin(), h0.end());
  std::sort(rest.begin(), rest.end(), [](const auto& x, const auto& y) {
    if (std::get<0>(x) != std::get<0>(y)) return std::get<0>(x) < std::get<0>(y);
    if (std::get<1>(x) != std::get<1>(y)) return std::get<1>(x) < std::get<1>(y);
    if (std::get<2>(x) != std::get<2>(y)) return std::get<2>(x) < std::get<2>(y);
    if (bits(std::get<1>(x)) != bits(std::get<1>(y))) return bits(std::get<1>(x)) < bits(std::get<1>(y));
    return bits(std::get<2>(x)) < bits(std::get<2>(y));
  });
  Fnv h;
  h.u64(h0.size());
  for (const auto& [b, d] : h0) {
    h.f64(b);
    h.f64(d);
  }
  h.u64(rest.size());
  for (const auto& [dim, b, d] : rest) {
    h.u64(std::uint64_t(dim));
    h.f64(b);
    h.f64(d);
  }
  count = pairs.size();
  return h.h;
}

ST reference_tree(const std::vector<double>& coords, double cut) {
  auto simplices = alpha_reference::weighted_alpha_complex_3d(coords, cut);
  std::stable_sort(simplices.begin(), simplices.end(),
                   [](const auto& a, const auto& b) { return a.vertices.size() < b.vertices.size(); });
  ST st;
  for (const auto& s : simplices) st.insert_simplex(s.vertices, s.filtration);
  return st;
}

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

std::vector<double> cube(int n, std::uint64_t seed, double wmax = 0, double scale = 1, double offset = 0) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0, 1);
  std::vector<double> c;
  for (int i = 0; i < n; ++i) {
    const double x = offset + scale * u(rng), y = offset + scale * u(rng), z = offset + scale * u(rng);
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

ST projective_plane(std::uint64_t seed) {
  const int tris[10][3] = {{0, 1, 2}, {0, 2, 3}, {0, 3, 4}, {0, 4, 5}, {0, 5, 1},
                           {1, 2, 4}, {2, 3, 5}, {3, 4, 1}, {4, 5, 2}, {5, 1, 3}};
  std::mt19937_64 rng(seed);
  std::uniform_int_distribution<int> u(0, 3);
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
      for (int j = i + 1; j < 3; ++j) f = std::max(f, st.filtration(st.find({t[i], t[j]})));
    st.insert_simplex({t[0], t[1], t[2]}, f);
  }
  return st;
}

ST flag_complex(int n, int dim, double cutoff, std::uint64_t seed, bool vertex_values) {
  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> u(0, 1);
  std::uniform_int_distribution<int> small(0, 2);
  const std::size_t count = static_cast<std::size_t>(n);
  std::vector<std::array<double, 2>> p(count);
  for (auto& q : p) q = {u(rng), u(rng)};
  ST st;
  for (int v = 0; v < n; ++v) st.insert_simplex({v}, vertex_values ? 0.1 * small(rng) : 0.0);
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

/// The native test's comparison (same_pairs), made again before recording.
bool same_canonical(const std::vector<tdageom::DiagramPair>& a, const std::vector<tdageom::DiagramPair>& b) {
  std::size_t ca = 0, cb = 0;
  return a.size() == b.size() && canonical_digest(a, ca) == canonical_digest(b, cb);
}

}  // namespace

int main() {
  std::printf(
      "# Recorded by test/native/record_alpha_gudhi.cpp (see its header) on 2026-10-16 from base commit\n"
      "# 9bbbef70, with GUDHI 3.x headers (Simplex_tree, Persistent_cohomology, Field_Zp) and the\n"
      "# frozen alpha builder test/native/alpha_reference.hpp, clang++ -std=c++17 -O1\n"
      "# -ffp-contract=off, linked with rust/tda-core-c (release). Read by\n"
      "# rust/tda-core/tests/alpha_native_gudhi.rs.\n"
      "# input <name> <points> <coords digest>\n"
      "# order <name> <cut bits> <digest of GUDHI's simplices in the documented order> <count>\n"
      "# pairs <name> <cut bits> <field> <canonical digest of GUDHI's pairs> <count>\n"
      "# complex <name> <dimensions> <value bits> <facet offsets> <facets>   (the tree's filtration order)\n"
      "# xpairs <name> <field> <canonical digest of GUDHI's pairs> <count>\n");
  for (const auto& in : alpha_inputs()) {
    {
      Fnv h;
      h.u64(in.coords.size());
      for (const double x : in.coords) h.f64(x);
      std::printf("input\t%s\t%zu\t%016" PRIx64 "\n", in.name.c_str(), in.coords.size() / 4, h.h);
    }
    for (const double cut : in.cuts) {
      ST st = reference_tree(in.coords, cut);
      struct S {
        std::vector<int> asc;
        double value;
      };
      std::vector<S> theirs;
      for (auto sh : st.filtration_simplex_range()) {
        S s{{}, st.filtration(sh)};
        for (auto v : st.simplex_vertex_range(sh)) s.asc.insert(s.asc.begin(), int(v));
        theirs.push_back(std::move(s));
      }
      std::stable_sort(theirs.begin(), theirs.end(), [](const S& a, const S& b) {
        if (a.value != b.value) return a.value < b.value;
        if (a.asc.size() != b.asc.size()) return a.asc.size() < b.asc.size();
        return a.asc < b.asc;
      });
      Fnv h;
      h.u64(theirs.size());
      for (const auto& s : theirs) {
        h.u64(s.asc.size());
        for (const int v : s.asc) h.u64(std::uint64_t(v));
        h.f64(s.value);
      }
      // The native test: the C++ bulk order is this list.
      const auto f = tdageom::weighted_alpha_filtration_3d(in.coords);
      const auto order = tdageom::filtration_order(f, cut);
      Fnv mine;
      mine.u64(order.order.size());
      for (const std::uint32_t id : order.order) {
        int d = 0;
        std::size_t i = 0;
        order.locate(id, d, i);
        mine.u64(std::size_t(d) + 1);
        for (std::size_t j = 0; j <= std::size_t(d); ++j)
          mine.u64(std::uint64_t(f.simplices[d][i * (std::size_t(d) + 1) + j]));
        mine.f64(f.values[d][i]);
      }
      if (mine.h != h.h) fail(in.name + ": the C++ order differs from GUDHI's simplices");
      std::printf("order\t%s\t%s\t%016" PRIx64 "\t%zu\n", in.name.c_str(), hex(cut).c_str(), h.h, theirs.size());
      const tdageom::AlphaOrderedView view(f, order);
      for (const int field : kFields) {
        const auto want = gudhi_pairs(st, field);
        if (!same_canonical(tdageom::persistence_diagram(view, field), want))
          fail(in.name + ": the C++ reducer differs from GUDHI");
        std::size_t count = 0;
        const std::uint64_t digest = canonical_digest(want, count);
        std::printf("pairs\t%s\t%s\t%d\t%016" PRIx64 "\t%zu\n", in.name.c_str(), hex(cut).c_str(), field, digest, count);
      }
    }
  }

  std::vector<std::pair<std::string, ST>> complexes;
  for (std::uint64_t s = 1; s <= 6; ++s) complexes.emplace_back("rp2_" + std::to_string(s), projective_plane(s));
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
  {
    ST st;
    st.insert_simplex_and_subfaces({0, 1, 2}, 1.0);
    st.insert_simplex_and_subfaces({0, 1, 3}, 1.0);
    st.insert_simplex_and_subfaces({0, 2, 3}, 2.0);
    st.insert_simplex_and_subfaces({1, 2, 3}, 2.0);
    st.insert_simplex_and_subfaces({4, 5, 6, 7}, 0.5);
    complexes.emplace_back("hollow_and_filled_tetrahedra", st);
  }
  for (auto& [name, st] : complexes) {
    const auto cx = explicit_complex(st);
    std::printf("complex\t%s\t", name.c_str());
    for (std::size_t i = 0; i < cx.dimensions.size(); ++i) std::printf("%s%u", i ? "," : "", unsigned(cx.dimensions[i]));
    std::printf("\t");
    for (std::size_t i = 0; i < cx.values.size(); ++i) std::printf("%s%s", i ? "," : "", hex(cx.values[i]).c_str());
    std::printf("\t");
    for (std::size_t i = 0; i < cx.facet_offsets.size(); ++i) std::printf("%s%u", i ? "," : "", cx.facet_offsets[i]);
    std::printf("\t");
    for (std::size_t i = 0; i < cx.facets.size(); ++i) std::printf("%s%u", i ? "," : "", cx.facets[i]);
    std::printf("\n");
    std::vector<int> fields(std::begin(kFields), std::end(kFields));
    if (name == "rp2_3") fields.push_back(46337);
    for (const int field : fields) {
      const auto want = gudhi_pairs(st, field);
      if (!same_canonical(tdageom::persistence_diagram(cx, field), want)) fail(name + ": the C++ reducer differs from GUDHI");
      std::size_t count = 0;
      const std::uint64_t digest = canonical_digest(want, count);
      std::printf("xpairs\t%s\t%d\t%016" PRIx64 "\t%zu\n", name.c_str(), field, digest, count);
    }
  }
  return 0;
}
