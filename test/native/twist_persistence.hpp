// Persistence of an explicit filtered cell complex by boundary-matrix
// reduction, over the prime field Z/p.
//
// A NATIVE-TEST ORACLE, NOT PART OF THE MODULE (since 2026-10-11): the module
// reduces every complex with this reducer's Rust port,
// rust/tda-core/src/persistence (the same pairs, in the same order, with the
// same error texts), and its zigzag engine is rust/tda-core/src/zigzag.rs.
// This file (until then src/geom/twist_persistence.hpp) stays here for one
// release as the oracle of test_tree_persistence.cpp,
// test_alpha_persistence.cpp and zigzag_fast.hpp; nothing in src/ includes it.
//
// Input: any type that lists cells in filtration order 0..size()-1 and gives,
// per cell k, dimension(k), value(k) and boundary(k, out): the indices of its
// facets. Every facet must come before its coface; anything else is refused.
// A simplicial complex lists the d + 1 facets of a d-simplex, facet j being
// the one that omits the j-th LARGEST vertex (for an edge {a < b} that is
// [a, b]); the boundary is then sum_j (-1)^j facet_j. A view that also has
// `max_boundary_size()` is a general cell complex (cubical cells, a
// FastZigzag cone): any number of facets per cell of dimension >= 2, exactly
// two vertices per edge, and its facets listed so that the same alternating
// signs give a boundary operator (boundary of boundary zero). `FilteredComplex`
// below is the plain explicit form; test/native/alpha_complex.hpp has a view
// over the alpha builder's own arrays (src/persistent_cohomology.cpp had views
// of the Rust core's complexes and cubical cells until the Rust port replaced
// this reducer in the module). Nothing here is specific to one builder.
//
// Output: the persistence diagram as pairs (dimension, birth, death) with the
// cells that create and destroy each class (indices into the input order;
// death_simplex = kNoSimplex for an essential class), in the DOCUMENTED ORDER:
// by dimension; within a dimension the finite pairs in the order of their
// death cell, then the essential classes (death +infinity) in the order of
// their birth cell. A finite pair is kept only if value(death) - value(birth)
// > 0: a pair of length zero is a point on the diagonal, not a class.
//
// The pairs are those of the index filtration (the cells in the input order,
// one at a time). For a fixed order that pairing is unique: each cell either
// creates a class or destroys one, and which class it destroys is determined
// (Edelsbrunner, Letscher and Zomorodian, "Topological persistence and
// simplification", Discrete Comput. Geom. 28, 2002; Zomorodian and Carlsson,
// "Computing persistent homology", Discrete Comput. Geom. 33, 2005, for an
// arbitrary field). The diagram of the value filtration is that pairing read
// through value(), with the pairs of length zero left out; it does not depend
// on how ties among equal values are ordered, the pairing itself does.
//
// Method.
//   * Dimension 0: the elder rule (Edelsbrunner and Harer, "Computational
//     Topology: An Introduction", AMS 2010, section VII.1), by union-find
//     over the vertices. A vertex creates a component. An edge whose
//     endpoints are in different components merges them, and the YOUNGER of
//     the two dies: the one whose oldest vertex comes later in the filtration
//     order; its class is the pair (that oldest vertex, the edge). The merged
//     component keeps the older oldest vertex. An edge whose endpoints are
//     already connected creates a 1-cycle and closes no class here. This is
//     the index pairing in dimension 0 (the column of a negative edge reduces
//     to the younger of the two oldest vertices), computed in near-linear
//     time. The components left at the end are the essential classes of
//     dimension 0, born at their oldest vertices.
//   * Dimensions >= 1, persistence_diagram(): the standard column reduction
//     with the twist (clearing) optimisation of
//       Chao Chen and Michael Kerber, "Persistent homology computation with a
//       twist", 27th European Workshop on Computational Geometry (EuroCG),
//       2011, pp. 197-200:
//     columns are reduced by decreasing dimension, and a column whose cell is
//     already the pivot of a reduced column one dimension up is zero and is
//     skipped.
//   * Dimensions >= 1, persistence_diagram_cohomology(): the coboundary
//     matrices, by increasing dimension, with clearing from below and the
//     columns taken youngest first (Bauer's Ripser order); the same pairing
//     by the duality of de Silva, Morozov and Vejdemo-Johansson. A truncated
//     flag complex needs almost no work this way (its top dimension is never
//     reduced), and almost all of it the homology way.
//   persistence_diagram_auto() picks between the last two by the shape of the
//   complex; all three give the same pairs in the same order.
//   * The coefficient field is Z/p for a prime p <= 2^31 - 1 (a prime, the
//     largest value of an int). Every operation of Field is exact up to it:
//     a sum of two elements is below 2^32, a product is taken in 64 bits, and
//     an inverse comes from a table for p < 2^16 and from Fermat's a^(p - 2)
//     above. validate_coefficient_field() says which check failed.
//
// No per-cell allocation; the reduced columns of one dimension are held at a
// time (the cohomology reduction also holds the cofacet lists of the whole
// complex, one 32-bit index per facet incidence).
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace tdageom {

/// The death cell of an essential class.
constexpr std::uint32_t kNoSimplex = std::numeric_limits<std::uint32_t>::max();

struct DiagramPair {
  int dimension = 0;
  double birth = 0;
  double death = 0;
  /// The cells that create and destroy the class, as indices in the input
  /// order; death_simplex is kNoSimplex for an essential class.
  std::uint32_t birth_simplex = kNoSimplex;
  std::uint32_t death_simplex = kNoSimplex;
};

/// An explicit filtered complex: cell k is the k-th in filtration order.
struct FilteredComplex {
  std::vector<std::uint8_t> dimensions;
  std::vector<double> values;
  /// Size size() + 1; the facets of k are facets[facet_offsets[k] ..
  /// facet_offsets[k + 1]), as cell indices, facet j omitting the j-th
  /// vertex in one vertex order fixed for the whole complex (the signs
  /// (-1)^j then give a boundary; any such order gives the same pairs).
  std::vector<std::uint32_t> facet_offsets;
  std::vector<std::uint32_t> facets;

  std::uint32_t size() const { return std::uint32_t(values.size()); }
  int dimension(std::uint32_t k) const { return dimensions[k]; }
  double value(std::uint32_t k) const { return values[k]; }
  int boundary(std::uint32_t k, std::uint32_t* out) const {
    const std::uint32_t a = facet_offsets[k], b = facet_offsets[std::size_t(k) + 1];
    std::copy(facets.begin() + a, facets.begin() + b, out);
    return int(b - a);
  }
};

/// A coefficient field Z/p needs p prime; every int p > 1 that is prime is
/// accepted (the largest, 2^31 - 1, is prime; see Field). Throws
/// std::invalid_argument otherwise.
inline void validate_coefficient_field(int p) {
  if (p <= 1) throw std::invalid_argument("coefficient field must be a prime, got " + std::to_string(p));
  for (std::int64_t i = 2; i * i <= p; ++i) {
    if (p % i == 0) {
      throw std::invalid_argument("coefficient field must be a prime, got " + std::to_string(p));
    }
  }
}

namespace detail_twist {

constexpr std::uint32_t kNone = std::numeric_limits<std::uint32_t>::max();

/// Whether a view is a general cell complex (it says how long a boundary can
/// be) rather than a simplicial one (d + 1 facets per d-simplex).
template <class C, class = void>
struct is_cell_complex : std::false_type {};
template <class C>
struct is_cell_complex<C, std::void_t<decltype(std::declval<const C&>().max_boundary_size())>>
    : std::true_type {};

/// Reads boundaries and checks them: the facet count (d + 1 for a simplex;
/// two vertices for an edge and at least one facet otherwise for a general
/// cell) and that every facet precedes its coface.
template <class Complex>
class BoundaryReader {
 public:
  BoundaryReader(const Complex& cx, int top) : cx_(cx) {
    if constexpr (is_cell_complex<Complex>::value) {
      buffer_.resize(std::max<std::size_t>(std::size_t(cx.max_boundary_size()), 2));
    } else {
      buffer_.resize(std::size_t(top) + 1);
    }
  }

  /// The facets of cell k (dimension d >= 1), checked; returns their number.
  int read(std::uint32_t k, int d) {
    const int m = cx_.boundary(k, buffer_.data());
    bool count_ok;
    if constexpr (is_cell_complex<Complex>::value) {
      count_ok = d == 1 ? m == 2 : m >= 1;
    } else {
      count_ok = m == d + 1;
    }
    if (!count_ok) {
      throw std::invalid_argument("filtered complex: cell " + std::to_string(k) + " of dimension " +
                                  std::to_string(d) + " lists " + std::to_string(m) + " facets");
    }
    for (int j = 0; j < m; ++j) {
      if (buffer_[std::size_t(j)] >= k) {
        throw std::invalid_argument("filtered complex: a facet of cell " + std::to_string(k) +
                                    " does not precede it in the filtration order");
      }
    }
    return m;
  }
  /// The facets of cell k without the checks (read() has seen it before).
  int reread(std::uint32_t k) { return cx_.boundary(k, buffer_.data()); }
  const std::uint32_t* data() const { return buffer_.data(); }
  std::uint32_t operator[](int j) const { return buffer_[std::size_t(j)]; }

 private:
  const Complex& cx_;
  std::vector<std::uint32_t> buffer_;
};

/// Dimension 0 by the elder rule (see the top of this file): union-find over
/// the vertices, each component remembering its oldest vertex (the smallest
/// filtration index among its vertices).
class ElderRule {
 public:
  explicit ElderRule(std::uint32_t num_cells) : slot_of_(num_cells, kNone) {}

  /// Vertex k (a cell index) creates a component.
  void add_vertex(std::uint32_t k) {
    slot_of_[k] = std::uint32_t(parent_.size());
    parent_.push_back(std::uint32_t(parent_.size()));
    size_.push_back(1);
    oldest_.push_back(k);
    vertices_.push_back(k);
  }

  /// Edge k between the vertices a and b. Returns true if it merged two
  /// components (it destroys a class: a pair (oldest vertex of the younger
  /// component, k) is appended to `pairs` unless its length is zero), false
  /// if a and b were already connected (it creates a 1-cycle).
  template <class ValueOf>
  bool add_edge(std::uint32_t k, std::uint32_t a, std::uint32_t b, const ValueOf& value,
                std::vector<DiagramPair>& pairs) {
    std::uint32_t ra = find(slot(a, k));
    std::uint32_t rb = find(slot(b, k));
    if (ra == rb) return false;
    // The younger component dies: its oldest vertex is the later one.
    if (oldest_[ra] > oldest_[rb]) std::swap(ra, rb);  // now ra is the elder
    const std::uint32_t born = oldest_[rb];
    if (value(k) - value(born) > 0) pairs.push_back({0, value(born), value(k), born, k});
    // Union by size; the root that stays takes the elder's oldest vertex.
    if (size_[ra] < size_[rb]) std::swap(ra, rb);
    parent_[rb] = ra;
    size_[ra] += size_[rb];
    oldest_[ra] = std::min(oldest_[ra], oldest_[rb]);
    return true;
  }

  /// One essential class per component left, born at its oldest vertex, in
  /// the order of those vertices.
  template <class ValueOf>
  void essential(const ValueOf& value, std::vector<DiagramPair>& out) {
    const double inf = std::numeric_limits<double>::infinity();
    for (const std::uint32_t k : vertices_) {
      if (oldest_[find(slot_of_[k])] == k) out.push_back({0, value(k), inf, k, kNoSimplex});
    }
  }

 private:
  std::uint32_t slot(std::uint32_t vertex, std::uint32_t edge) const {
    const std::uint32_t s = slot_of_[vertex];
    if (s == kNone) {
      throw std::invalid_argument("filtered complex: edge " + std::to_string(edge) + " lists cell " +
                                  std::to_string(vertex) + ", which is not a vertex, as a facet");
    }
    return s;
  }

  // Path halving.
  std::uint32_t find(std::uint32_t s) {
    while (parent_[s] != s) {
      parent_[s] = parent_[parent_[s]];
      s = parent_[s];
    }
    return s;
  }

  std::vector<std::uint32_t> slot_of_;  // cell index -> slot, kNone for non-vertices
  std::vector<std::uint32_t> parent_;
  std::vector<std::uint32_t> size_;
  std::vector<std::uint32_t> oldest_;   // per root: the oldest vertex's cell index
  std::vector<std::uint32_t> vertices_; // the vertices, in filtration order
};

/// Coefficients mod p, for a prime p <= 2^31 - 1: Z/2 needs none; an
/// inverse table below 2^16 (256 KiB at most); Fermat's a^(p - 2) above.
class Field {
 public:
  explicit Field(int p) : p_(std::uint32_t(p)) {
    if (p_ > 2 && p_ < (1u << 16)) {
      inverse_.assign(p_, 0);
      inverse_[1] = 1;
      for (std::uint32_t i = 2; i < p_; ++i) {
        inverse_[i] = std::uint32_t((std::uint64_t(p_) - std::uint64_t(p_ / i) * inverse_[p_ % i] % p_) % p_);
      }
    }
  }
  bool is_z2() const { return p_ == 2; }
  std::uint32_t p() const { return p_; }
  std::uint32_t negate(std::uint32_t a) const { return a == 0 ? 0 : p_ - a; }
  std::uint32_t mul(std::uint32_t a, std::uint32_t b) const {
    return std::uint32_t(std::uint64_t(a) * b % p_);
  }
  std::uint32_t add(std::uint32_t a, std::uint32_t b) const {
    const std::uint32_t s = a + b;
    return s >= p_ ? s - p_ : s;
  }
  std::uint32_t inverse(std::uint32_t a) const {
    if (a < inverse_.size()) return inverse_[a];
    std::uint64_t base = a % p_, acc = 1;
    for (std::uint32_t e = p_ - 2; e > 0; e >>= 1) {
      if (e & 1) acc = acc * base % p_;
      base = base * base % p_;
    }
    return std::uint32_t(acc);
  }

 private:
  std::uint32_t p_;
  std::vector<std::uint32_t> inverse_;
};

/// The reduced columns of one dimension, packed one after another.
struct ColumnStore {
  std::vector<std::uint32_t> rows;
  std::vector<std::uint32_t> coefficients;  // empty over Z/2
  std::vector<std::uint32_t> start;         // per stored column, + 1 sentinel
  ColumnStore() { start.push_back(0); }
  std::uint32_t add(const std::vector<std::uint32_t>& r, const std::vector<std::uint32_t>& c) {
    rows.insert(rows.end(), r.begin(), r.end());
    coefficients.insert(coefficients.end(), c.begin(), c.end());
    start.push_back(std::uint32_t(rows.size()));
    return std::uint32_t(start.size() - 2);
  }
};

/// col += factor * (stored column `owner`), where factor cancels the entry
/// of col at row `pivot_at` (the last entry for homology, the first for
/// cohomology). Both columns are sorted ascending.
inline void add_scaled(const Field& F, std::vector<std::uint32_t>& col, std::vector<std::uint32_t>& coef,
                       const ColumnStore& store, std::uint32_t owner, std::uint32_t col_pivot_coef,
                       std::uint32_t stored_pivot_coef, std::vector<std::uint32_t>& scratch,
                       std::vector<std::uint32_t>& scratch_coef) {
  const std::uint32_t a = store.start[owner], b = store.start[std::size_t(owner) + 1];
  const std::uint32_t factor = F.mul(F.negate(col_pivot_coef), F.inverse(stored_pivot_coef));
  scratch.clear();
  scratch_coef.clear();
  std::size_t i = 0;
  std::uint32_t j = a;
  while (i < col.size() || j < b) {
    if (j == b || (i < col.size() && col[i] < store.rows[j])) {
      scratch.push_back(col[i]);
      scratch_coef.push_back(coef[i]);
      ++i;
    } else if (i == col.size() || store.rows[j] < col[i]) {
      scratch.push_back(store.rows[j]);
      scratch_coef.push_back(F.mul(factor, store.coefficients[j]));
      ++j;
    } else {
      const std::uint32_t c = F.add(coef[i], F.mul(factor, store.coefficients[j]));
      if (c != 0) {
        scratch.push_back(col[i]);
        scratch_coef.push_back(c);
      }
      ++i;
      ++j;
    }
  }
  col.swap(scratch);
  coef.swap(scratch_coef);
}

}  // namespace detail_twist

/// The persistence diagram of `cx` over Z/`field`, by homology with the
/// twist (see the top of this file for the output and its order).
template <class Complex>
std::vector<DiagramPair> persistence_diagram(const Complex& cx, int field) {
  using detail_twist::kNone;
  validate_coefficient_field(field);
  const std::uint32_t n = cx.size();
  std::vector<DiagramPair> out;
  if (n == 0) return out;

  int top = 0;
  for (std::uint32_t k = 0; k < n; ++k) top = std::max(top, cx.dimension(k));
  const auto value = [&cx](std::uint32_t k) { return cx.value(k); };
  detail_twist::BoundaryReader<Complex> boundary(cx, top);

  std::vector<std::vector<DiagramPair>> finite(std::size_t(top) + 1);
  std::vector<std::uint8_t> positive(n, 0);

  // ---- dimension 0 (and the sign of every edge): the elder rule ----------
  std::vector<DiagramPair> essential0;
  {
    detail_twist::ElderRule h0(n);
    for (std::uint32_t k = 0; k < n; ++k) {
      const int d = cx.dimension(k);
      if (d == 0) {
        h0.add_vertex(k);
        positive[k] = 1;
      } else if (d == 1) {
        boundary.read(k, 1);
        if (!h0.add_edge(k, boundary[0], boundary[1], value, finite[0])) positive[k] = 1;
      }
    }
    h0.essential(value, essential0);
  }

  // ---- dimensions >= 1: twist reduction, top dimension first ------------
  const detail_twist::Field F(field);
  std::vector<std::uint32_t> pivot_of(n, kNone);  // row -> reduced column holding it as pivot
  std::vector<std::uint32_t> col, coef, scratch, scratch_coef;
  std::vector<std::pair<std::uint32_t, std::uint32_t>> entries;
  for (int d = top; d >= 2; --d) {
    detail_twist::ColumnStore store;
    for (std::uint32_t k = 0; k < n; ++k) {
      if (cx.dimension(k) != d) continue;
      if (pivot_of[k] != kNone) continue;  // cleared: positive, paired one dimension up
      const int m = boundary.read(k, d);
      col.assign(boundary.data(), boundary.data() + m);
      if (F.is_z2()) {
        std::sort(col.begin(), col.end());
        while (!col.empty()) {
          const std::uint32_t owner = pivot_of[col.back()];
          if (owner == kNone) break;
          const auto* r0 = store.rows.data() + store.start[owner];
          const auto* r1 = store.rows.data() + store.start[std::size_t(owner) + 1];
          scratch.clear();
          std::set_symmetric_difference(col.begin(), col.end(), r0, r1, std::back_inserter(scratch));
          col.swap(scratch);
        }
        coef.clear();
      } else {
        // facet j carries (-1)^j
        entries.clear();
        for (int j = 0; j < m; ++j) entries.push_back({col[std::size_t(j)], (j % 2 == 0) ? 1u : F.p() - 1});
        std::sort(entries.begin(), entries.end());
        col.clear();
        coef.clear();
        for (const auto& e : entries) {
          col.push_back(e.first);
          coef.push_back(e.second);
        }
        while (!col.empty()) {
          const std::uint32_t owner = pivot_of[col.back()];
          if (owner == kNone) break;
          const std::uint32_t last = store.start[std::size_t(owner) + 1] - 1;
          detail_twist::add_scaled(F, col, coef, store, owner, coef.back(), store.coefficients[last],
                                   scratch, scratch_coef);
        }
      }
      if (col.empty()) {
        positive[k] = 1;
        continue;
      }
      const std::uint32_t low = col.back();
      pivot_of[low] = store.add(col, coef);
      if (value(k) - value(low) > 0) {
        finite[std::size_t(d) - 1].push_back({d - 1, value(low), value(k), low, k});
      }
    }
  }

  // ---- assemble in the documented order ------------------------------------
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<std::vector<DiagramPair>> essential(std::size_t(top) + 1);
  for (std::uint32_t k = 0; k < n; ++k) {
    const int d = cx.dimension(k);
    if (d >= 1 && positive[k] && pivot_of[k] == kNone) {
      essential[std::size_t(d)].push_back({d, value(k), inf, k, kNoSimplex});
    }
  }
  essential[0] = std::move(essential0);
  for (int d = 0; d <= top; ++d) {
    out.insert(out.end(), finite[std::size_t(d)].begin(), finite[std::size_t(d)].end());
    out.insert(out.end(), essential[std::size_t(d)].begin(), essential[std::size_t(d)].end());
  }
  return out;
}

/// The same diagram as persistence_diagram(), computed by cohomology for the
/// dimensions >= 1: the coboundary matrix of each dimension k, columns
/// (k-cells) taken from the youngest to the oldest, a column's pivot being
/// its earliest cofacet, with clearing from below (a k-cell that killed a
/// (k-1)-class is skipped). Same index pairing (for a fixed order the pairing
/// of persistent cohomology is the pairing of persistent homology: de Silva,
/// Morozov and Vejdemo-Johansson, "Dualities in persistent (co)homology",
/// Inverse Problems 27, 2011; Bauer, "Ripser", J. Appl. Comput. Topology
/// 2021, which this follows), emitted in the same order. Dimension 0 is the
/// same elder rule.
///
/// Why both: the homology reduction must reduce every positive column of
/// the top dimension to zero, and a truncated flag complex (a Rips
/// 2-skeleton) has almost only such columns, while in cohomology the top
/// dimension needs no reduction at all and most columns of the other
/// dimensions are apparent pairs that need none either.
template <class Complex>
std::vector<DiagramPair> persistence_diagram_cohomology(const Complex& cx, int field) {
  using detail_twist::kNone;
  validate_coefficient_field(field);
  const std::uint32_t n = cx.size();
  std::vector<DiagramPair> out;
  if (n == 0) return out;

  int top = 0;
  for (std::uint32_t k = 0; k < n; ++k) top = std::max(top, cx.dimension(k));
  const auto value = [&cx](std::uint32_t k) { return cx.value(k); };
  detail_twist::BoundaryReader<Complex> boundary(cx, top);

  // ---- cofacets, ascending, with the sign of the facet ----------------------
  // (the (-1)^j of facet j in the boundary; only the parity is stored)
  std::vector<std::uint32_t> cof_start(std::size_t(n) + 1, 0);
  for (std::uint32_t k = 0; k < n; ++k) {
    const int d = cx.dimension(k);
    if (d == 0) continue;
    const int m = boundary.read(k, d);
    for (int j = 0; j < m; ++j) ++cof_start[std::size_t(boundary[j]) + 1];
  }
  for (std::uint32_t k = 0; k < n; ++k) cof_start[std::size_t(k) + 1] += cof_start[k];
  std::vector<std::uint32_t> cof_rows(cof_start[n]);
  std::vector<std::uint8_t> cof_odd(field == 2 ? 0 : cof_start[n]);
  {
    std::vector<std::uint32_t> fill(cof_start.begin(), cof_start.end() - 1);
    for (std::uint32_t k = 0; k < n; ++k) {
      const int d = cx.dimension(k);
      if (d == 0) continue;
      const int m = boundary.reread(k);
      for (int j = 0; j < m; ++j) {
        const std::uint32_t f = boundary[j];
        if (field != 2) cof_odd[fill[f]] = std::uint8_t(j & 1);
        cof_rows[fill[f]++] = k;  // k increases, so each list is ascending
      }
    }
  }

  std::vector<std::vector<DiagramPair>> finite(std::size_t(top) + 1);
  std::vector<std::uint8_t> death(n, 0);  // killed a class one dimension down

  // ---- dimension 0: the elder rule -------------------------------------------
  std::vector<DiagramPair> essential0;
  {
    detail_twist::ElderRule h0(n);
    for (std::uint32_t k = 0; k < n; ++k) {
      const int d = cx.dimension(k);
      if (d == 0) {
        h0.add_vertex(k);
      } else if (d == 1) {
        boundary.reread(k);
        if (h0.add_edge(k, boundary[0], boundary[1], value, finite[0])) death[k] = 1;
      }
    }
    h0.essential(value, essential0);
  }

  // ---- dimensions 1 .. top - 1: coboundary columns, youngest first ---------
  const detail_twist::Field F(field);
  std::vector<std::vector<std::uint32_t>> essential(std::size_t(top) + 1);
  std::vector<std::uint32_t> pivot_of(n, kNone);  // row -> stored column holding it as pivot
  std::vector<std::uint32_t> col, coef, scratch, scratch_coef;
  for (int d = 1; d < top; ++d) {
    detail_twist::ColumnStore store;
    for (std::uint32_t k = n; k-- > 0;) {
      if (cx.dimension(k) != d || death[k]) continue;  // cleared: killed a (d-1)-class
      const std::uint32_t a = cof_start[k], b = cof_start[std::size_t(k) + 1];
      col.assign(cof_rows.begin() + a, cof_rows.begin() + b);
      if (F.is_z2()) {
        coef.clear();
        while (!col.empty()) {
          const std::uint32_t owner = pivot_of[col.front()];
          if (owner == kNone) break;
          const auto* r0 = store.rows.data() + store.start[owner];
          const auto* r1 = store.rows.data() + store.start[std::size_t(owner) + 1];
          scratch.clear();
          std::set_symmetric_difference(col.begin(), col.end(), r0, r1, std::back_inserter(scratch));
          col.swap(scratch);
        }
      } else {
        coef.resize(col.size());
        for (std::uint32_t i = a; i < b; ++i) coef[i - a] = cof_odd[i] ? F.p() - 1 : 1u;
        while (!col.empty()) {
          const std::uint32_t owner = pivot_of[col.front()];
          if (owner == kNone) break;
          detail_twist::add_scaled(F, col, coef, store, owner, coef.front(),
                                   store.coefficients[store.start[owner]], scratch, scratch_coef);
        }
      }
      if (col.empty()) {
        essential[std::size_t(d)].push_back(k);
        continue;
      }
      const std::uint32_t tau = col.front();
      death[tau] = 1;
      pivot_of[tau] = store.add(col, coef);
      if (value(tau) - value(k) > 0) finite[std::size_t(d)].push_back({d, value(k), value(tau), k, tau});
    }
  }

  // ---- the top dimension: no cofacets; what is not a death is essential -----
  if (top >= 1) {
    for (std::uint32_t k = 0; k < n; ++k) {
      if (cx.dimension(k) == top && !death[k]) essential[std::size_t(top)].push_back(k);
    }
  }

  // ---- assemble in the documented order -------------------------------------
  const double inf = std::numeric_limits<double>::infinity();
  for (int d = 0; d <= top; ++d) {
    auto& f = finite[std::size_t(d)];
    if (d >= 1) {
      std::sort(f.begin(), f.end(),
                [](const DiagramPair& x, const DiagramPair& y) { return x.death_simplex < y.death_simplex; });
    }
    out.insert(out.end(), f.begin(), f.end());
    if (d == 0) {
      out.insert(out.end(), essential0.begin(), essential0.end());
    } else {
      auto& e = essential[std::size_t(d)];
      std::sort(e.begin(), e.end());
      for (std::uint32_t k : e) out.push_back({d, value(k), inf, k, kNoSimplex});
    }
  }
  return out;
}

namespace detail_twist {

/// Whether the top dimension has more cells than the one below it (a
/// truncated flag complex, such as a Rips 2-skeleton, does by far).
template <class Complex>
bool top_outnumbers_below(const Complex& cx) {
  std::vector<std::uint64_t> count;
  for (std::uint32_t k = 0; k < cx.size(); ++k) {
    const std::size_t d = std::size_t(cx.dimension(k));
    if (count.size() <= d) count.resize(d + 1, 0);
    ++count[d];
  }
  return count.size() >= 2 && count[count.size() - 1] > count[count.size() - 2];
}

}  // namespace detail_twist

/// The diagram by whichever reduction suits the complex; both give the same
/// pairs in the same order. Cohomology when the top dimension outnumbers the
/// one below (measured natively on a Rips 2-skeleton of 200 points, 1.33
/// million simplices: 45 ms against 2,777 ms for homology), homology
/// otherwise (a 10,000-point alpha complex: 21 ms against 32 ms).
template <class Complex>
std::vector<DiagramPair> persistence_diagram_auto(const Complex& cx, int field) {
  return detail_twist::top_outnumbers_below(cx) ? persistence_diagram_cohomology(cx, field)
                                                : persistence_diagram(cx, field);
}

}  // namespace tdageom
