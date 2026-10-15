// ORACLE (test/native only). Until 2026-10-15 this file was src/geom/witness_complex.hpp
// and part of the module; the module now runs its Rust port,
// rust/tda-core/src/geometry/witness.rs, which gives the same bits
// (test_rust_geometry.cpp compares them). Kept unchanged below as the
// reference of the native tests.
//
// Euclidean weak witness complex, relaxed and filtered.
//
// Definitions. L (the landmarks) is a subset of W (the witnesses, here every
// input point), and d(w, l) is the SQUARED Euclidean distance.
//   * A simplex s of L is weakly witnessed by w when d(w, l) <= d(w, l') for
//     every l in s and every l' in L \ s (V. de Silva and G. Carlsson,
//     "Topological estimation using witness complexes", Symposium on
//     Point-Based Graphics 2004).
//   * Relaxed by a >= 0 (the package's maxSquaredRelaxation, a squared length):
//     s is a-witnessed by w when d(w, l) <= d(w, l') + a for every l in s and
//     every l' in L \ s (the relaxed witness of J.-D. Boissonnat, L. J. Guibas
//     and S. Y. Oudot, "Manifold reconstruction in arbitrary dimensions using
//     witness complexes", Discrete Comput. Geom. 42, 2009, on squared
//     distances).
//   * The complex at a holds every simplex that is a-witnessed and whose faces
//     all are; the filtration value of s is the smallest a at which s is in
//     it. The output is the complex at maxSquaredRelaxation, up to
//     maxSimplexDim, with those values.
//
// Value of one simplex. For one witness w write D = max over l in s of
// d(w, l) and m = min over l' in L \ s of d(w, l'). w a-witnesses s exactly
// when D - a <= m, so the smallest a for w is rel_w(s) = D - m when D > m,
// and 0 otherwise. The value of s is then
//   f(s) = max( min over witnesses w of rel_w(s), max over facets t of f(t) ),
// the second term because a simplex enters no earlier than its faces; it is
// computed dimension by dimension, every facet's value final before its
// cofaces are reached. Over the witnesses whose relaxation allows s at all
// (D - maxSquaredRelaxation <= m, tested in that form; a NaN maxSquaredRelaxation allows
// nothing).
//
// Enumeration. Order w's landmarks by (d(w, l), landmark id): positions 0, 1,
// 2, .... The minimum m over L \ s is the distance at the FIRST position s
// skips (positions after s's farthest landmark have distance >= D and only
// matter for prefixes, where rel is 0 either way). So the simplices w
// a-witnesses with k + 1 landmarks are: the first k + 1 positions (no
// landmark skipped; rel 0, allowed unless a is NaN), and, for each skipped
// first position g <= k, the positions 0 .. g - 1 together with any k + 1 - g
// positions after g whose distances p satisfy p - a <= d(g) (they stop
// qualifying at the first that fails, since distances only grow along the
// order), with rel = (farthest distance) - d(g). Every such set is listed once
// (its first skipped position is unique), and a set is extended only while it
// is in the complex built so far: it is a face of everything it extends.
// Witnesses that a-witness no k-simplex with all faces present are dropped
// for the later dimensions: if w a-witnesses a (k+1)-simplex with all faces
// present, it a-witnesses that simplex minus its farthest landmark (same
// first skipped position, smaller farthest distance), a k-simplex with all
// faces present.
//
// Nearest landmarks: per witness, the landmarks in ascending (d(w, l),
// landmark id) order, materialized only as far as the enumeration reads them
// (NearestLandmarkRows: this module's kd-tree, src/geom/kdtree.hpp, in
// dimensions 2 and 3, a partial selection over all landmarks otherwise; the
// full sorted table of src/geom/sampling.hpp, nearest_landmark_table, is
// their reference). Landmarks: deterministic farthest-point sampling seeded
// at index 0 (sampling.hpp). Simplices live in a hash table per dimension
// keyed by the sorted landmark ids (SimplexStore). Only the weak (relaxed)
// variant is implemented.
//
// Until 2026-10-05 this enumeration was a transcription of GUDHI 3.11's
// Witness_complex::create_complex / add_all_faces_of_dimension and
// all_faces_in; it is now written from the definitions above, and
// facets_present keeps the design of GUDHI's all_faces_in (look up every
// facet, keep the largest facet value). Its output is the same simplices with
// the same values, bit for bit, emitted in another order
// (test/native/test_witness_fast.cpp compares them sorted against the frozen
// pre-rewrite builder; test/witness_voc.test.mjs compares the engine's
// ordered result with the recording).
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "kdtree.hpp"
#include "sampling.hpp"

namespace tdageom {

struct WitnessSimplex {
  std::vector<int> vertices;  // ascending landmark ids
  double filtration = 0;
};

/// A witness complex by dimension: `vertices[k]` holds k + 1 ascending
/// landmark ids per k-simplex, `values[k]` the simplices' filtration values,
/// in the order they were first witnessed.
struct WitnessComplex {
  std::vector<std::vector<int>> vertices;
  std::vector<std::vector<double>> values;

  std::size_t num_simplices() const {
    std::size_t n = 0;
    for (const auto& v : values) n += v.size();
    return n;
  }
};

namespace detail_witness {

using LandmarkRow = std::vector<std::pair<int, double>>;

/// Per witness, the landmarks in ascending (squared distance, landmark id)
/// order, materialized on demand.
///
/// The first `initial_width` entries of every row are computed up front; a
/// read past what a row holds recomputes it with twice as many entries (or as
/// many as were asked for), which gives the same entries in front because the
/// order is a strict total order. Distances are computed as
/// sampling.hpp's dist2 computes them (witness minus landmark per
/// coordinate, squared, summed in coordinate order; the kd-tree subtracts the
/// other way round, which squares to the same bits), so every value has the
/// bits of the corresponding `nearest_landmark_table` entry. Coordinates must
/// be finite (the kd-tree refuses others).
class NearestLandmarkRows {
 public:
  using Entry = std::pair<int, double>;  // (landmark id, squared distance)

  NearestLandmarkRows(const std::vector<double>& pts, int dim,
                      const std::vector<int>& landmarks,
                      std::size_t initial_width)
      : pts_(pts.data()),
        dim_(dim),
        n_(pts.size() / static_cast<std::size_t>(dim)),
        num_landmarks_(landmarks.size()) {
    landmark_coords_.reserve(num_landmarks_ * std::size_t(dim));
    for (const int lm : landmarks) {
      const double* p = pts_ + std::size_t(lm) * std::size_t(dim);
      landmark_coords_.insert(landmark_coords_.end(), p, p + dim);
    }
    // The kd-tree pays off once a row is a small part of the landmark set.
    use_tree_ = (dim == 2 || dim == 3) && num_landmarks_ > kTreeThreshold;
    if (use_tree_) tree_.build(landmark_coords_.data(), num_landmarks_, dim);
    width_ = std::min(std::max<std::size_t>(initial_width, 1), num_landmarks_);
    size_.assign(n_, static_cast<std::uint32_t>(width_));
    overflow_of_.assign(n_, -1);
    base_.resize(n_ * width_);
    for (std::size_t w = 0; w < n_; ++w) fill(w, width_, base_.data() + w * width_);
  }

  std::size_t num_witnesses() const { return n_; }
  std::size_t num_landmarks() const { return num_landmarks_; }

  /// Whether witness w's row has an entry i (i < number of landmarks);
  /// materializes it if needed. Every id()/dist2() read must follow a has().
  bool has(std::size_t w, std::size_t i) {
    if (i >= num_landmarks_) return false;
    if (i >= size_[w]) grow(w, i + 1);
    return true;
  }

  int id(std::size_t w, std::size_t i) const { return row(w)[i].first; }
  double dist2(std::size_t w, std::size_t i) const { return row(w)[i].second; }

 private:
  // Measured in wasm on uniform clouds (k = 8): the kd-tree overtakes the
  // scan over all landmarks between 30 and 100 landmarks.
  static constexpr std::size_t kTreeThreshold = 64;

  const double* pts_;
  int dim_;
  std::size_t n_;
  std::size_t num_landmarks_;
  std::vector<double> landmark_coords_;
  bool use_tree_ = false;
  KDTree tree_;
  KDTree::KnnScratch knn_scratch_;
  std::vector<Entry> all_scratch_;
  std::size_t width_ = 0;
  std::vector<Entry> base_;                // width_ entries per witness
  std::vector<std::uint32_t> size_;        // entries materialized per witness
  std::vector<std::int32_t> overflow_of_;  // index into overflow_, or -1
  std::vector<std::vector<Entry>> overflow_;

  const Entry* row(std::size_t w) const {
    const std::int32_t o = overflow_of_[w];
    return o < 0 ? base_.data() + w * width_ : overflow_[std::size_t(o)].data();
  }

  void grow(std::size_t w, std::size_t need) {
    std::size_t count = std::max<std::size_t>(need, 2 * std::size_t(size_[w]));
    count = std::min(count, num_landmarks_);
    std::int32_t o = overflow_of_[w];
    if (o < 0) {
      o = static_cast<std::int32_t>(overflow_.size());
      overflow_.emplace_back();
      overflow_of_[w] = o;
    }
    auto& out = overflow_[std::size_t(o)];
    out.resize(count);
    fill(w, count, out.data());
    size_[w] = static_cast<std::uint32_t>(count);
  }

  // The `count` nearest landmarks of witness w, ascending (dist2, id).
  void fill(std::size_t w, std::size_t count, Entry* out) {
    const double* q = pts_ + w * std::size_t(dim_);
    if (use_tree_) {
      const auto& hits = tree_.knn_into(q, count, knn_scratch_);
      for (std::size_t i = 0; i < count; ++i) {
        out[i] = Entry(static_cast<int>(hits[i].index), hits[i].dist2);
      }
      return;
    }
    if (2 * count >= num_landmarks_) {
      // A long row: sort them all.
      auto& all = all_scratch_;
      all.resize(num_landmarks_);
      for (std::size_t k = 0; k < num_landmarks_; ++k) {
        const double* l = landmark_coords_.data() + k * std::size_t(dim_);
        all[k] = Entry(static_cast<int>(k), detail_sampling::dist2(q, l, dim_));
      }
      std::sort(all.begin(), all.end(), [](const Entry& a, const Entry& b) {
        return a.second < b.second || (a.second == b.second && a.first < b.first);
      });
      std::copy(all.begin(), all.begin() + std::ptrdiff_t(count), out);
      return;
    }
    // A short row: keep the `count` best seen so far, sorted. Landmarks come
    // in ascending id, so a later landmark at an equal distance goes after
    // the ones already kept, which is the (distance, id) order.
    std::size_t kept = 0;
    for (std::size_t k = 0; k < num_landmarks_; ++k) {
      const double* l = landmark_coords_.data() + k * std::size_t(dim_);
      const double d = detail_sampling::dist2(q, l, dim_);
      std::size_t at;
      if (kept < count) {
        at = kept++;
      } else if (d < out[count - 1].second) {
        at = count - 1;
      } else {
        continue;
      }
      while (at > 0 && d < out[at - 1].second) {
        out[at] = out[at - 1];
        --at;
      }
      out[at] = Entry(static_cast<int>(k), d);
    }
  }
};

/// Rows served from a precomputed table (one fully materialized row per
/// witness, ascending distance), for callers that already hold one. Landmark
/// ids must be non-negative (they index the vertex table).
class TableRows {
 public:
  explicit TableRows(const std::vector<LandmarkRow>& table) : table_(table) {
    for (const auto& row : table_) {
      for (const auto& e : row) {
        if (e.first < 0) {
          throw std::invalid_argument(
              "weak_witness_complex: landmark ids must be non-negative, got " +
              std::to_string(e.first));
        }
      }
    }
  }
  std::size_t num_witnesses() const { return table_.size(); }
  bool has(std::size_t w, std::size_t i) const { return i < table_[w].size(); }
  int id(std::size_t w, std::size_t i) const { return table_[w][i].first; }
  double dist2(std::size_t w, std::size_t i) const { return table_[w][i].second; }
  int max_landmark_id() const {
    int m = -1;
    for (const auto& row : table_)
      for (const auto& e : row) m = std::max(m, e.first);
    return m;
  }

 private:
  const std::vector<LandmarkRow>& table_;
};

/// The complex under construction: find() looks a simplex up by its sorted
/// landmark ids; insert_simplex() adds it, or lowers its value when the new
/// one is strictly smaller (the value is a minimum over witnesses); value()
/// reads it. Every vertex range handed in here is already sorted ascending.
/// Vertices (one landmark id) sit in a direct table; k-simplices for k >= 1
/// in an open-addressing hash table per dimension, keyed by the sorted tuple.
class SimplexStore {
 public:
  static constexpr std::int64_t kAbsent = -1;

  explicit SimplexStore(std::size_t num_landmarks)
      : vertex_present_(num_landmarks, 0), vertex_index_(num_landmarks, 0) {
    out_.vertices.resize(1);
    out_.values.resize(1);
  }

  /// Record index of the simplex with sorted vertices v[0..m), or kAbsent.
  std::int64_t find(const int* v, std::size_t m) const {
    if (m == 1) {
      const std::size_t x = static_cast<std::size_t>(v[0]);
      return vertex_present_[x] ? std::int64_t(vertex_index_[x]) : kAbsent;
    }
    if (m >= tables_.size() || tables_[m].mask == 0) return kAbsent;
    const Table& t = tables_[m];
    for (std::size_t s = hash(v, m) & t.mask;; s = (s + 1) & t.mask) {
      const std::uint32_t r = t.slots[s];
      if (r == 0) return kAbsent;
      if (same_tuple(v, keys(m) + std::size_t(r - 1) * m, m)) return std::int64_t(r - 1);
    }
  }

  double value(std::size_t m, std::int64_t record) const {
    return out_.values[m - 1][std::size_t(record)];
  }

  void insert_simplex(const int* v, std::size_t m, double filtration) {
    if (m == 1) {
      const std::size_t x = static_cast<std::size_t>(v[0]);
      if (!vertex_present_[x]) {
        vertex_present_[x] = 1;
        vertex_index_[x] = static_cast<std::uint32_t>(out_.values[0].size());
        out_.vertices[0].push_back(v[0]);
        out_.values[0].push_back(filtration);
      } else {
        double& f = out_.values[0][vertex_index_[x]];
        if (f > filtration) f = filtration;
      }
      return;
    }
    if (m >= tables_.size()) tables_.resize(m + 1);
    if (out_.values.size() < m) {
      out_.vertices.resize(m);
      out_.values.resize(m);
    }
    Table& t = tables_[m];
    auto& vals = out_.values[m - 1];
    if (2 * (vals.size() + 1) > t.slots.size()) rehash(m, std::max<std::size_t>(16, 2 * t.slots.size()));
    for (std::size_t s = hash(v, m) & t.mask;; s = (s + 1) & t.mask) {
      const std::uint32_t r = t.slots[s];
      if (r == 0) {
        auto& ks = out_.vertices[m - 1];
        ks.insert(ks.end(), v, v + m);
        vals.push_back(filtration);
        t.slots[s] = static_cast<std::uint32_t>(vals.size());
        return;
      }
      if (same_tuple(v, keys(m) + std::size_t(r - 1) * m, m)) {
        double& f = vals[r - 1];
        if (f > filtration) f = filtration;
        return;
      }
    }
  }

  WitnessComplex take() {
    while (out_.values.size() > 1 && out_.values.back().empty()) {
      out_.values.pop_back();
      out_.vertices.pop_back();
    }
    if (out_.values.size() == 1 && out_.values[0].empty()) {
      out_.values.clear();
      out_.vertices.clear();
    }
    return std::move(out_);
  }

 private:
  struct Table {
    std::vector<std::uint32_t> slots;  // record index + 1, 0 = empty
    std::size_t mask = 0;
  };

  std::vector<char> vertex_present_;
  std::vector<std::uint32_t> vertex_index_;
  std::vector<Table> tables_;  // tables_[m]: simplices with m vertices, m >= 2
  WitnessComplex out_;         // records live here (keys and values by dimension)

  const int* keys(std::size_t m) const { return out_.vertices[m - 1].data(); }

  // A plain loop: std::equal on ints becomes a memcmp call, which costs more
  // than the comparison itself for tuples this short.
  static bool same_tuple(const int* a, const int* b, std::size_t m) {
    for (std::size_t i = 0; i < m; ++i) {
      if (a[i] != b[i]) return false;
    }
    return true;
  }

  static std::size_t hash(const int* v, std::size_t m) {
    std::uint64_t h = 0x9e3779b97f4a7c15ull ^ std::uint64_t(m);
    for (std::size_t i = 0; i < m; ++i) {
      h ^= static_cast<std::uint32_t>(v[i]);
      h *= 0xbf58476d1ce4e5b9ull;
      h ^= h >> 31;
    }
    return static_cast<std::size_t>(h ^ (h >> 29));
  }

  void rehash(std::size_t m, std::size_t capacity) {
    Table& t = tables_[m];
    t.slots.assign(capacity, 0);
    t.mask = capacity - 1;
    const auto& vals = out_.values[m - 1];
    for (std::size_t r = 0; r < vals.size(); ++r) {
      std::size_t s = hash(keys(m) + r * m, m) & t.mask;
      while (t.slots[s] != 0) s = (s + 1) & t.mask;
      t.slots[s] = static_cast<std::uint32_t>(r + 1);
    }
  }
};

/// The simplex being grown by the enumeration, kept sorted so every lookup is
/// by vertex set.
class WorkingSimplex {
 public:
  void push(int id) {
    if (size_ == sorted_.size()) sorted_.resize(2 * size_ + 4);
    std::size_t at = size_++;
    while (at > 0 && sorted_[at - 1] > id) {
      sorted_[at] = sorted_[at - 1];
      --at;
    }
    sorted_[at] = id;
  }
  void pop(int id) {
    std::size_t at = 0;
    while (sorted_[at] != id) ++at;
    for (--size_; at < size_; ++at) sorted_[at] = sorted_[at + 1];
  }
  const int* data() const { return sorted_.data(); }
  std::size_t size() const { return size_; }

 private:
  std::vector<int> sorted_;
  std::size_t size_ = 0;
};

/// Whether every facet of `simplex` is in the complex; if so, `value` is
/// raised to the largest facet value (a simplex enters no earlier than its
/// faces). A vertex has no facet.
inline bool facets_present(const WorkingSimplex& simplex, double& value, const SimplexStore& sc,
                           std::vector<int>& facet) {
  const std::size_t m = simplex.size();
  if (m == 1) return true;
  const int* v = simplex.data();
  facet.resize(m - 1);
  for (std::size_t omit = 0; omit < m; ++omit) {
    std::size_t at = 0;
    for (std::size_t i = 0; i < m; ++i) {
      if (i != omit) facet[at++] = v[i];
    }
    const std::int64_t record = sc.find(facet.data(), m - 1);
    if (record == SimplexStore::kAbsent) return false;
    const double f = sc.value(m - 1, record);
    if (f > value) value = f;
  }
  return true;
}

/// The k-simplices witness w a-witnesses (see "Enumeration" at the top of
/// this file), each entered into the complex at max(rel_w, its facets'
/// values) or lowered to that. Returns whether w a-witnessed at least one
/// k-simplex whose facets are all present.
template <class Rows>
class WitnessRound {
 public:
  WitnessRound(Rows& rows, SimplexStore& sc, double alpha2, WorkingSimplex& simplex, std::vector<int>& facet)
      : rows_(rows), sc_(sc), alpha2_(alpha2), simplex_(simplex), facet_(facet) {}

  bool run(std::size_t w, std::size_t k) {
    w_ = w;
    witnessed_ = false;
    const std::size_t size = k + 1;
    // First skipped position g = 0, 1, ..., size - 1: positions 0 .. g - 1
    // (grown one at a time), then size - g positions after g. A prefix that
    // is not in the complex rules out every larger g and the full prefix.
    std::size_t taken = 0;
    bool prefix_present = true;
    for (std::size_t g = 0; g < size; ++g) {
      if (!rows_.has(w, g)) break;  // fewer landmarks than g + 1
      if (g > 0) {
        simplex_.push(rows_.id(w, g - 1));
        ++taken;
        if (sc_.find(simplex_.data(), simplex_.size()) == SimplexStore::kAbsent) {
          prefix_present = false;
          break;
        }
      }
      extend(g + 1, size - g, rows_.dist2(w, g));
    }
    // The first `size` positions: nothing skipped, rel 0 (allowed unless a
    // is NaN: D - NaN <= +inf is false).
    if (prefix_present && taken + 1 == size && rows_.has(w, size - 1) &&
        rows_.dist2(w, size - 1) - alpha2_ <= std::numeric_limits<double>::infinity()) {
      const int last = rows_.id(w, size - 1);
      simplex_.push(last);
      offer(0.0);
      simplex_.pop(last);
    }
    for (std::size_t p = taken; p-- > 0;) simplex_.pop(rows_.id(w, p));
    return witnessed_;
  }

 private:
  // Adds `remaining` positions from `start` on, each within the relaxation
  // of m (the distance at the first skipped position).
  void extend(std::size_t start, std::size_t remaining, double m) {
    for (std::size_t p = start; rows_.has(w_, p); ++p) {
      const double d = rows_.dist2(w_, p);
      if (!(d - alpha2_ <= m)) break;  // and so is every later position
      const int landmark = rows_.id(w_, p);
      simplex_.push(landmark);
      if (remaining == 1) {
        offer(d > m ? d - m : 0.0);
      } else if (sc_.find(simplex_.data(), simplex_.size()) != SimplexStore::kAbsent) {
        extend(p + 1, remaining - 1, m);
      }
      simplex_.pop(landmark);
    }
  }

  // The current simplex, a-witnessed by w_ with relaxation `rel`.
  void offer(double rel) {
    double value = rel;
    if (!facets_present(simplex_, value, sc_, facet_)) return;
    witnessed_ = true;
    sc_.insert_simplex(simplex_.data(), simplex_.size(), value);
  }

  Rows& rows_;
  SimplexStore& sc_;
  double alpha2_;
  WorkingSimplex& simplex_;
  std::vector<int>& facet_;
  std::size_t w_ = 0;
  bool witnessed_ = false;
};

/// The relaxed weak witness complex at a = max_alpha_square, simplices up to
/// max_simplex_dimension, dimension by dimension (see the top of this file).
template <class Rows>
WitnessComplex create_complex(Rows& rows, std::size_t num_landmarks,
                              double max_alpha_square, int max_simplex_dimension) {
  if (max_alpha_square < 0) {
    throw std::invalid_argument(
        "weak_witness_complex: squared relaxation parameter must be "
        "non-negative");
  }
  if (max_simplex_dimension < 0) {
    throw std::invalid_argument(
        "weak_witness_complex: max_simplex_dimension must be non-negative");
  }
  SimplexStore complex(num_landmarks);
  WorkingSimplex simplex;
  std::vector<int> facet;
  WitnessRound<Rows> round(rows, complex, max_alpha_square, simplex, facet);

  // Witnesses still witnessing, in input order (dropping one keeps the
  // order of the others).
  std::vector<std::size_t> active(rows.num_witnesses());
  for (std::size_t w = 0; w < active.size(); ++w) active[w] = w;
  for (std::size_t k = 0; !active.empty() && k <= static_cast<std::size_t>(max_simplex_dimension); ++k) {
    std::size_t kept = 0;
    for (const std::size_t w : active) {
      if (round.run(w, k)) active[kept++] = w;
    }
    active.resize(kept);
  }
  return complex.take();
}

}  // namespace detail_witness

/// The complex as one WitnessSimplex per simplex (by dimension, then in the
/// order first witnessed).
inline std::vector<WitnessSimplex> witness_simplices(const WitnessComplex& c) {
  std::vector<WitnessSimplex> out;
  out.reserve(c.num_simplices());
  for (std::size_t k = 0; k < c.values.size(); ++k) {
    const std::size_t m = k + 1;
    for (std::size_t r = 0; r < c.values[k].size(); ++r) {
      WitnessSimplex s;
      s.vertices.assign(c.vertices[k].begin() + std::ptrdiff_t(r * m),
                        c.vertices[k].begin() + std::ptrdiff_t((r + 1) * m));
      s.filtration = c.values[k][r];
      out.push_back(std::move(s));
    }
  }
  return out;
}

// Weak witness complex over an explicit landmark set.
//
// `landmark_table` is one row per witness, each row listing (landmark id,
// squared distance) ascending by distance — the shape sampling.hpp's
// nearest_landmark_table produces. Vertex ids in the result are landmark ids,
// i.e. positions in the landmark list (non-negative).
inline std::vector<WitnessSimplex> weak_witness_complex_from_table(
    const std::vector<detail_witness::LandmarkRow>& landmark_table,
    double max_alpha_square, int max_simplex_dimension) {
  detail_witness::TableRows rows(landmark_table);
  const int max_id = rows.max_landmark_id();
  return witness_simplices(detail_witness::create_complex(
      rows, static_cast<std::size_t>(max_id + 1), max_alpha_square,
      max_simplex_dimension));
}

// Full Euclidean weak witness complex from flat coordinates: deterministic
// farthest-point landmark selection seeded at index 0, then the enumeration
// above. This is the single entry point used by both the WASM bindings and
// the native tests, so they cannot drift apart.
inline WitnessComplex euclidean_weak_witness_complex_by_dimension(
    const std::vector<double>& points, int dim, int num_landmarks,
    double max_alpha_square, int max_simplex_dimension) {
  if (dim <= 0) {
    throw std::invalid_argument(
        "euclidean_weak_witness_complex: dim must be positive");
  }
  if (points.size() % static_cast<std::size_t>(dim) != 0) {
    throw std::invalid_argument(
        "euclidean_weak_witness_complex: points length must be a multiple of "
        "dim");
  }
  if (num_landmarks < 1) {
    throw std::invalid_argument(
        "euclidean_weak_witness_complex: num_landmarks must be at least 1");
  }
  const std::size_t num_points = points.size() / static_cast<std::size_t>(dim);
  if (num_points < 1) {
    throw std::invalid_argument(
        "euclidean_weak_witness_complex: need at least 1 point");
  }
  // Same order of refusals as create_complex, before any work.
  if (max_alpha_square < 0) {
    throw std::invalid_argument(
        "weak_witness_complex: squared relaxation parameter must be "
        "non-negative");
  }
  if (max_simplex_dimension < 0) {
    throw std::invalid_argument(
        "weak_witness_complex: max_simplex_dimension must be non-negative");
  }
  for (const double x : points) {
    if (!std::isfinite(x)) {
      throw std::invalid_argument(
          "euclidean_weak_witness_complex: coordinates must be finite");
    }
  }

  // starting_point = 0 keeps landmark selection reproducible for identical
  // input.
  const std::vector<int> landmarks = choose_n_farthest_points(
      points, dim, static_cast<std::size_t>(num_landmarks),
      /*starting_point=*/0);
  if (landmarks.empty()) {
    throw std::runtime_error(
        "euclidean_weak_witness_complex: landmark selection produced no "
        "landmarks");
  }

  // Eight entries per row cover what the enumeration reads up to dimension 3
  // on typical clouds (measured: 6 on average, 12 at most, on uniform clouds
  // of 300 and 10,000 points); rows that need more grow on demand.
  detail_witness::NearestLandmarkRows rows(points, dim, landmarks, 8);
  return detail_witness::create_complex(rows, landmarks.size(), max_alpha_square,
                                        max_simplex_dimension);
}

inline std::vector<WitnessSimplex> euclidean_weak_witness_complex(
    const std::vector<double>& points, int dim, int num_landmarks,
    double max_alpha_square, int max_simplex_dimension) {
  return witness_simplices(euclidean_weak_witness_complex_by_dimension(
      points, dim, num_landmarks, max_alpha_square, max_simplex_dimension));
}

}  // namespace tdageom
