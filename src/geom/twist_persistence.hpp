// Persistence of an explicit filtered simplicial complex by boundary-matrix
// reduction, with output identical to GUDHI's Persistent_cohomology.
//
// Input: any type that lists simplices in filtration order 0..size()-1 and
// gives, per simplex k, dimension(k), value(k) and boundary(k, out): the
// indices of its facets in GUDHI's boundary order (facet j omits the j-th
// LARGEST vertex; for an edge {a < b} that is [a, b]). Every facet must come
// before its coface; anything else is refused. `FilteredComplex` below is the
// plain explicit form; src/geom/alpha_complex.hpp has a view over the alpha
// builder's own arrays. Nothing here is alpha-specific.
//
// Output: the pairs the wasm module has always returned for a simplex tree
// (persistencePairsOfTree in src/persistent_cohomology.cpp): GUDHI's
// Persistent_cohomology with persistence_dim_max = true, listed by
// intervals_in_dimension(0), ..., intervals_in_dimension(top). Same pairs,
// same order, same values. Specifically:
//   - finite pairs of dimension d, in the order of their death simplex;
//   - then the essential classes of dimension d (death +infinity): for
//     d >= 1 in the order of their birth simplex (GUDHI keeps them in a
//     std::map keyed by it); for d = 0 the union-find roots in vertex order,
//     then the entries of GUDHI's std::unordered_map of 0-cocycles in that
//     map's own iteration order;
//   - a finite pair is dropped unless value(death) - value(birth) > 0, the
//     exact test GUDHI applies (its interval_length_policy at length 0).
//
// Method. Two reductions with the same output: persistence_diagram()
// (homology) and persistence_diagram_cohomology(); persistence_diagram_auto()
// picks one by the shape of the complex (see there).
//   * Dimensions >= 1, persistence_diagram(): the standard column reduction
//     over Z/p with the twist (clearing) optimisation of
//       Chao Chen and Michael Kerber, "Persistent homology computation with a
//       twist", 27th European Workshop on Computational Geometry (EuroCG),
//       2011, pp. 197-200:
//     columns are reduced by decreasing dimension, and a column whose simplex
//     is already the pivot of a reduced column one dimension up is zero and
//     is skipped. For a fixed order of the simplices the persistence pairing
//     is unique (each simplex starts or ends at most one interval of the
//     index filtration), so this reduction and GUDHI's cohomology produce
//     the same pairs in every dimension >= 1, over every field.
//   * Dimensions >= 1, persistence_diagram_cohomology(): the coboundary
//     matrices, by increasing dimension, with clearing from below and the
//     columns taken youngest first (Bauer's Ripser order); the same pairing
//     by the duality of de Silva, Morozov and Vejdemo-Johansson. A truncated
//     flag complex needs almost no work this way (its top dimension is never
//     reduced), and almost all of it the homology way.
//   * Dimension 0: GUDHI does NOT use the index pairing there. Its union-find
//     applies the elder rule to filtration VALUES and, on a tie, kills the
//     class of the edge's larger-labelled endpoint; it also keeps the
//     creators of merged components in a std::unordered_map, whose iteration
//     order is the order of the essential H0 bars. To list the same bars in
//     the same order, update_cohomology_groups_edge and the essential-H0 loop
//     of compute_persistent_cohomology are transcribed from
//       GUDHI 3.11.0, include/gudhi/Persistent_cohomology.h (MIT),
//     operation for operation, including the union by rank of
//       Boost 1.92, boost/pending/detail/disjoint_sets.hpp (link_sets),
//     on a std::unordered_map<std::uint32_t, std::uint32_t> driven through the
//     same sequence of find / erase / operator[] calls, so that its iteration
//     order is the one GUDHI's map has in the same binary.
//   * The coefficient field is checked exactly as GUDHI's Field_Zp::init
//     checks it (include/gudhi/Persistent_cohomology/Field_Zp.h), same
//     exception type and message, so the raw exports keep their errors.
//
// Unlike the GUDHI path this needs no simplex tree, no annotation matrix and
// no per-simplex allocation; the reduced columns of one dimension are held at
// a time (the cohomology reduction also holds the cofacet lists of the whole
// complex, one 32-bit index per facet incidence).
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tdageom {

struct DiagramPair {
  int dimension = 0;
  double birth = 0;
  double death = 0;
};

/// An explicit filtered complex: simplex k is the k-th in filtration order.
struct FilteredComplex {
  std::vector<std::uint8_t> dimensions;
  std::vector<double> values;
  /// Size size() + 1; the facets of k are facets[facet_offsets[k] ..
  /// facet_offsets[k + 1]), as simplex indices, in GUDHI's boundary order.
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

/// The checks of GUDHI's Field_Zp::init, in its order and with its messages.
inline void validate_coefficient_field(int p) {
  if (p > 46337) {
    throw std::invalid_argument("Maximum homology_coeff_field allowed value is 46337");
  }
  if (p <= 1) throw std::invalid_argument("homology_coeff_field must be a prime number");
  for (int i = 2; i * i <= p; ++i) {
    if (p % i == 0) throw std::invalid_argument("homology_coeff_field must be a prime number");
  }
}

namespace detail_twist {

constexpr std::uint32_t kNone = std::numeric_limits<std::uint32_t>::max();

/// GUDHI's 0-dimensional persistence: transcription of
/// Persistent_cohomology::update_cohomology_groups_edge and of the
/// essential-H0 loop of compute_persistent_cohomology (GUDHI 3.11.0,
/// include/gudhi/Persistent_cohomology.h, MIT). Keys are filtration indices,
/// as GUDHI's are. The disjoint sets hold vertex keys only (GUDHI's never
/// link a vertex key with anything else), indexed here by vertex ordinal.
class GudhiZeroCocycles {
 public:
  explicit GudhiZeroCocycles(std::uint32_t num_simplices) : ordinal_(num_simplices, kNone) {}

  void add_vertex(std::uint32_t key) {
    ordinal_[key] = std::uint32_t(parent_.size());
    parent_.push_back(std::uint32_t(parent_.size()));
    rank_.push_back(0);
    key_of_.push_back(key);
    vertices_.push_back(key);
  }

  /// One edge, `v` its smaller-labelled endpoint and `u` its larger (GUDHI's
  /// Simplex_tree::endpoints(sigma) returns (u, v) in that sense). Returns
  /// true if the edge merged two components (a negative edge); a finite H0
  /// pair, if any, is appended to `pairs`.
  template <class ValueOf>
  bool add_edge(std::uint32_t sigma, std::uint32_t u, std::uint32_t v, const ValueOf& value,
                std::vector<DiagramPair>& pairs) {
    const std::uint32_t ku = key_of_[find(slot(u))];
    const std::uint32_t kv = key_of_[find(slot(v))];
    if (ku == kv) return false;  // same component: GUDHI creates a 1-cocycle
    link(ku, kv);
    std::uint32_t idx_coc_u, idx_coc_v;
    auto map_it_u = zero_cocycles_.find(ku);
    if (map_it_u == zero_cocycles_.end()) {
      idx_coc_u = ku;
    } else {
      idx_coc_u = map_it_u->second;
    }
    auto map_it_v = zero_cocycles_.find(kv);
    if (map_it_v == zero_cocycles_.end()) {
      idx_coc_v = kv;
    } else {
      idx_coc_v = map_it_v->second;
    }
    if (value(idx_coc_u) < value(idx_coc_v)) {  // kill [idx_coc_v], the younger
      if (value(sigma) - value(idx_coc_v) > 0) pairs.push_back({0, value(idx_coc_v), value(sigma)});
      if (kv != idx_coc_v) zero_cocycles_.erase(map_it_v);
      if (kv == key_of_[find(slot(kv))]) {
        if (ku != idx_coc_u) zero_cocycles_.erase(map_it_u);
        zero_cocycles_[kv] = idx_coc_u;
      }
    } else {  // kill [idx_coc_u]
      if (value(sigma) - value(idx_coc_u) > 0) pairs.push_back({0, value(idx_coc_u), value(sigma)});
      if (ku != idx_coc_u) zero_cocycles_.erase(map_it_u);
      if (ku == key_of_[find(slot(ku))]) {
        if (kv != idx_coc_v) zero_cocycles_.erase(map_it_v);
        zero_cocycles_[ku] = idx_coc_v;
      }
    }
    return true;
  }

  /// The infinite H0 bars, in GUDHI's order.
  template <class ValueOf>
  void essential(const ValueOf& value, std::vector<DiagramPair>& out) const {
    const double inf = std::numeric_limits<double>::infinity();
    for (const std::uint32_t key : vertices_) {
      const std::uint32_t s = ordinal_[key];
      if (parent_[s] == s && zero_cocycles_.find(key) == zero_cocycles_.end()) {
        out.push_back({0, value(key), inf});
      }
    }
    for (const auto& zero_idx : zero_cocycles_) out.push_back({0, value(zero_idx.second), inf});
  }

 private:
  std::uint32_t slot(std::uint32_t key) const {
    const std::uint32_t s = ordinal_[key];
    if (s == kNone) {
      throw std::invalid_argument("filtered complex: an edge lists simplex " + std::to_string(key) +
                                  ", which is not a vertex, as a facet");
    }
    return s;
  }

  // Path halving; the roots, which are all the transcription depends on, are
  // the same under any compression.
  std::uint32_t find(std::uint32_t s) {
    while (parent_[s] != s) {
      parent_[s] = parent_[parent_[s]];
      s = parent_[s];
    }
    return s;
  }

  // boost::detail::link_sets(p, rank, i, j) on two roots.
  void link(std::uint32_t key_i, std::uint32_t key_j) {
    const std::uint32_t i = slot(key_i), j = slot(key_j);
    if (i == j) return;
    if (rank_[i] > rank_[j]) {
      parent_[j] = i;
    } else {
      parent_[i] = j;
      if (rank_[i] == rank_[j]) ++rank_[j];
    }
  }

  std::vector<std::uint32_t> ordinal_;  // key -> slot, kNone for non-vertices
  std::vector<std::uint32_t> parent_;
  std::vector<int> rank_;
  std::vector<std::uint32_t> key_of_;
  std::vector<std::uint32_t> vertices_;
  std::unordered_map<std::uint32_t, std::uint32_t> zero_cocycles_;
};

/// Coefficients mod p: Z/2 needs none; otherwise an inverse table.
class Field {
 public:
  explicit Field(int p) : p_(std::uint32_t(p)) {
    if (p_ > 2) {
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
  std::uint32_t inverse(std::uint32_t a) const { return inverse_[a]; }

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

}  // namespace detail_twist

/// The persistence diagram of `cx` over Z/`field`, as GUDHI's
/// Persistent_cohomology lists it (see the top of this file).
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
  std::vector<std::uint32_t> boundary(std::size_t(top) + 1);
  const auto read_boundary = [&](std::uint32_t k, int d) {
    const int m = cx.boundary(k, boundary.data());
    if (m != d + 1) {
      throw std::invalid_argument("filtered complex: simplex " + std::to_string(k) + " of dimension " +
                                  std::to_string(d) + " lists " + std::to_string(m) + " facets");
    }
    for (int j = 0; j < m; ++j) {
      if (boundary[std::size_t(j)] >= k) {
        throw std::invalid_argument("filtered complex: a facet of simplex " + std::to_string(k) +
                                    " does not precede it in the filtration order");
      }
    }
    return m;
  };

  std::vector<std::vector<DiagramPair>> finite(std::size_t(top) + 1);
  std::vector<std::uint8_t> positive(n, 0);

  // ---- dimension 0 (and the sign of every edge) -------------------------
  std::vector<DiagramPair> essential0;
  {
    detail_twist::GudhiZeroCocycles h0(n);
    for (std::uint32_t k = 0; k < n; ++k) {
      const int d = cx.dimension(k);
      if (d == 0) {
        h0.add_vertex(k);
        positive[k] = 1;
      } else if (d == 1) {
        read_boundary(k, 1);
        // boundary order [smaller label, larger label] = [v, u]
        if (!h0.add_edge(k, boundary[1], boundary[0], value, finite[0])) positive[k] = 1;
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
      const int m = read_boundary(k, d);
      col.assign(boundary.begin(), boundary.begin() + m);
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
        // facet j of the GUDHI order carries (-1)^j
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
          const std::uint32_t a = store.start[owner], b = store.start[std::size_t(owner) + 1];
          // col += factor * stored, with factor chosen to cancel the pivot
          const std::uint32_t factor = F.mul(F.negate(coef.back()), F.inverse(store.coefficients[b - 1]));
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
      }
      if (col.empty()) {
        positive[k] = 1;
        continue;
      }
      const std::uint32_t low = col.back();
      pivot_of[low] = store.add(col, coef);
      if (value(k) - value(low) > 0) finite[std::size_t(d) - 1].push_back({d - 1, value(low), value(k)});
    }
  }

  // ---- assemble in GUDHI's order ----------------------------------------
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<std::vector<DiagramPair>> essential(std::size_t(top) + 1);
  for (std::uint32_t k = 0; k < n; ++k) {
    const int d = cx.dimension(k);
    if (d >= 1 && positive[k] && pivot_of[k] == kNone) essential[std::size_t(d)].push_back({d, value(k), inf});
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
/// (k-simplices) taken from the youngest to the oldest, a column's pivot
/// being its earliest cofacet, with clearing from below (a k-simplex that
/// killed a (k-1)-class is skipped). Same index pairing (for a fixed order
/// the pairing of persistent cohomology is the pairing of persistent
/// homology: de Silva, Morozov and Vejdemo-Johansson, "Dualities in
/// persistent (co)homology", Inverse Problems 27, 2011; Bauer, "Ripser", J.
/// Appl. Comput. Topology 2021, which this follows), emitted in the same
/// order. Dimension 0 is the same GUDHI transcription.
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
  std::vector<std::uint32_t> boundary(std::size_t(top) + 1);
  const auto read_boundary = [&](std::uint32_t k, int d) {
    const int m = cx.boundary(k, boundary.data());
    if (m != d + 1) {
      throw std::invalid_argument("filtered complex: simplex " + std::to_string(k) + " of dimension " +
                                  std::to_string(d) + " lists " + std::to_string(m) + " facets");
    }
    for (int j = 0; j < m; ++j) {
      if (boundary[std::size_t(j)] >= k) {
        throw std::invalid_argument("filtered complex: a facet of simplex " + std::to_string(k) +
                                    " does not precede it in the filtration order");
      }
    }
    return m;
  };

  // ---- cofacets, ascending, with the sign of the facet in GUDHI's order ----
  // (the (-1)^j of facet j in the boundary; only the parity is stored)
  std::vector<std::uint32_t> cof_start(std::size_t(n) + 1, 0);
  for (std::uint32_t k = 0; k < n; ++k) {
    const int d = cx.dimension(k);
    if (d == 0) continue;
    const int m = read_boundary(k, d);
    for (int j = 0; j < m; ++j) ++cof_start[std::size_t(boundary[std::size_t(j)]) + 1];
  }
  for (std::uint32_t k = 0; k < n; ++k) cof_start[std::size_t(k) + 1] += cof_start[k];
  std::vector<std::uint32_t> cof_rows(cof_start[n]);
  std::vector<std::uint8_t> cof_odd(field == 2 ? 0 : cof_start[n]);
  {
    std::vector<std::uint32_t> fill(cof_start.begin(), cof_start.end() - 1);
    for (std::uint32_t k = 0; k < n; ++k) {
      const int d = cx.dimension(k);
      if (d == 0) continue;
      const int m = cx.boundary(k, boundary.data());
      for (int j = 0; j < m; ++j) {
        const std::uint32_t f = boundary[std::size_t(j)];
        if (field != 2) cof_odd[fill[f]] = std::uint8_t(j & 1);
        cof_rows[fill[f]++] = k;  // k increases, so each list is ascending
      }
    }
  }

  std::vector<std::vector<std::pair<std::uint32_t, DiagramPair>>> finite(std::size_t(top) + 1);
  std::vector<std::uint8_t> death(n, 0);  // killed a class one dimension down

  // ---- dimension 0: GUDHI's union-find, transcribed (see persistence_diagram)
  std::vector<DiagramPair> essential0;
  {
    std::vector<DiagramPair> pairs0;
    detail_twist::GudhiZeroCocycles h0(n);
    for (std::uint32_t k = 0; k < n; ++k) {
      const int d = cx.dimension(k);
      if (d == 0) {
        h0.add_vertex(k);
      } else if (d == 1) {
        cx.boundary(k, boundary.data());
        const std::size_t before = pairs0.size();
        if (h0.add_edge(k, boundary[1], boundary[0], value, pairs0)) death[k] = 1;
        for (std::size_t i = before; i < pairs0.size(); ++i) finite[0].push_back({k, pairs0[i]});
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
          const std::uint32_t sa = store.start[owner], sb = store.start[std::size_t(owner) + 1];
          // col += factor * stored, with factor chosen to cancel the pivot (the front)
          const std::uint32_t factor = F.mul(F.negate(coef.front()), F.inverse(store.coefficients[sa]));
          scratch.clear();
          scratch_coef.clear();
          std::size_t i = 0;
          std::uint32_t j = sa;
          while (i < col.size() || j < sb) {
            if (j == sb || (i < col.size() && col[i] < store.rows[j])) {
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
      }
      if (col.empty()) {
        essential[std::size_t(d)].push_back(k);
        continue;
      }
      const std::uint32_t tau = col.front();
      death[tau] = 1;
      pivot_of[tau] = store.add(col, coef);
      if (value(tau) - value(k) > 0) finite[std::size_t(d)].push_back({tau, {d, value(k), value(tau)}});
    }
  }

  // ---- the top dimension: no cofacets; what is not a death is essential -----
  if (top >= 1) {
    for (std::uint32_t k = 0; k < n; ++k) {
      if (cx.dimension(k) == top && !death[k]) essential[std::size_t(top)].push_back(k);
    }
  }

  // ---- assemble in GUDHI's order --------------------------------------------
  const double inf = std::numeric_limits<double>::infinity();
  for (int d = 0; d <= top; ++d) {
    auto& f = finite[std::size_t(d)];
    std::sort(f.begin(), f.end(),
              [](const auto& x, const auto& y) { return x.first < y.first; });
    for (const auto& p : f) out.push_back(p.second);
    if (d == 0) {
      out.insert(out.end(), essential0.begin(), essential0.end());
    } else {
      auto& e = essential[std::size_t(d)];
      std::sort(e.begin(), e.end());
      for (std::uint32_t k : e) out.push_back({d, value(k), inf});
    }
  }
  return out;
}

namespace detail_twist {

/// Whether the top dimension has more simplices than the one below it (a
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
/// million simplices: 45 ms against 2,777 ms for homology and 930 ms for
/// GUDHI's cohomology), homology otherwise (a 10,000-point alpha complex:
/// 21 ms against 32 ms).
template <class Complex>
std::vector<DiagramPair> persistence_diagram_auto(const Complex& cx, int field) {
  return detail_twist::top_outnumbers_below(cx) ? persistence_diagram_cohomology(cx, field)
                                                : persistence_diagram(cx, field);
}

}  // namespace tdageom
