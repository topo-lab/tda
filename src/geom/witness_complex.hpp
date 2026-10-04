// Permissive (CGAL-free) Euclidean weak witness complex.
//
// GUDHI's witness complex is already CGAL-free in its core: only
// `Gudhi::witness_complex::Euclidean_witness_complex` touches CGAL, and it
// touches it for one thing — a CGAL kd-tree over the landmarks whose
// `incremental_nearest_neighbors(w)` yields, per witness, the landmarks in
// ascending squared-Euclidean distance. Here that search is this module's own
// kd-tree (src/geom/kdtree.hpp) for dimensions 2 and 3 and a partial selection
// over all landmarks for every other dimension; both yield the landmarks in
// ascending (squared distance, landmark id) order, the order the full sorted
// table of src/geom/sampling.hpp (`nearest_landmark_table`) gives.
//
// This header transcribes the enumeration itself so the witness path carries
// no GUDHI witness/subsampling headers either (those pull in Boost's
// unordered_flat_* containers, which are the reason persistent_cohomology.cpp
// has to patch BOOST_VERSION before including them).
//
// Transcribed from GUDHI 3.11.0 (MIT), verbatim in structure:
//   - `Gudhi::witness_complex::Witness_complex::create_complex`
//     and `::add_all_faces_of_dimension`  — gudhi/Witness_complex.h
//   - `all_faces_in`                      — gudhi/Witness_complex/all_faces_in.h
//   - the per-witness landmark iteration  — gudhi/Active_witness/Active_witness.h
//     and gudhi/Active_witness/Active_witness_iterator.h: GUDHI materializes
//     each witness's nearest-landmark list lazily from the kd-tree's
//     incremental search, one landmark past the last one the enumeration has
//     read; NearestLandmarkRows below does the same in blocks (a k-nearest
//     query, doubled whenever the enumeration reads past it). The rows are
//     prefixes of the full sorted table, entry for entry, so the enumeration
//     reads exactly what it read from the table.
//
// Filtration-value semantics come from the same source and are load-bearing:
//   - the relaxation of a witnessed simplex is `d(w, l) - norelax_dist2`,
//     where `norelax_dist2` is the first omitted squared distance for that
//     witness (0 while nothing has been omitted);
//   - a simplex's value is raised to the largest value among its facets
//     (`all_faces_in`), which keeps the filtration monotone;
//   - re-witnessing an existing simplex *lowers* its value but never raises
//     it, matching Gudhi::Simplex_tree::insert_simplex_raw.
// GUDHI keeps the complex in a Simplex_tree, whose find() and insert_simplex()
// sort a copy of the vertex range; SimplexStore below keys simplices by their
// sorted vertex tuple in a hash table per dimension, with the same semantics.
//
// Weak witness variant only, as before: a landmark joins a witness's simplex
// as soon as it is within the relaxation of that witness's nearest landmarks.
// The strong variant (gudhi/Strong_witness_complex.h) is not implemented.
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
/// order, materialized on demand (gudhi/Active_witness/Active_witness.h).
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

/// The subset of the SimplicialComplexForWitness concept that
/// Witness_complex::create_complex actually calls, with Simplex_tree's
/// semantics for each (gudhi/Simplex_tree.h):
///   find()           — looks the vertex SET up (Simplex_tree sorts a copy)
///   insert_simplex() — if the simplex is already present its filtration is
///                      lowered when the new value is strictly smaller and
///                      otherwise left alone
///   filtration()     — value of an existing simplex
/// Every vertex range handed in here is already sorted ascending. Vertices
/// (one landmark id) sit in a direct table; k-simplices for k >= 1 in an
/// open-addressing hash table per dimension, keyed by the sorted tuple.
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

/// The simplex being grown by the recursion, kept sorted so every lookup is
/// by vertex set (Simplex_tree::find sorts a copy for the same reason).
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

// gudhi/Witness_complex/all_faces_in.h. The facets of a sorted simplex are
// sorted; which facet is looked at first changes neither the answer nor the
// maximum.
inline bool all_faces_in(const WorkingSimplex& simplex, double* filtration_value,
                         const SimplexStore& sc, std::vector<int>& facet) {
  const std::size_t m = simplex.size();
  if (m == 1) return true;  // Add vertices unconditionally

  const int* v = simplex.data();
  facet.resize(m - 1);
  for (std::size_t not_i = 0; not_i < m; ++not_i) {
    std::size_t at = 0;
    for (std::size_t i = 0; i < m; ++i) {
      if (i != not_i) facet[at++] = v[i];
    }
    const std::int64_t facet_sh = sc.find(facet.data(), m - 1);
    if (facet_sh == SimplexStore::kAbsent) {
      return false;
    } else if (sc.value(m - 1, facet_sh) > *filtration_value) {
      *filtration_value = sc.value(m - 1, facet_sh);
    }
  }
  return true;
}

// gudhi/Witness_complex.h :: Witness_complex::add_all_faces_of_dimension,
// over row positions instead of Active_witness iterators: `curr` is the
// position of curr_l in witness w's row, and `rows.has(w, l)` is
// `l_it != end` (it materializes the entry, as Active_witness_iterator's
// increment does).
//
// `norelax_dist2` is passed by value on purpose: GUDHI does the same, so a
// deeper level's updates do not leak back into the caller's loop.
template <class Rows>
bool add_all_faces_of_dimension(int dim, double alpha2, double norelax_dist2,
                                std::size_t w, std::size_t curr,
                                WorkingSimplex& simplex, SimplexStore& sc,
                                Rows& rows, std::vector<int>& facet) {
  if (!rows.has(w, curr)) return false;
  bool will_be_active = false;
  std::size_t l = curr;
  if (dim > 0) {
    for (; rows.has(w, l) && rows.dist2(w, l) - alpha2 <= norelax_dist2; ++l) {
      const int landmark = rows.id(w, l);
      const double d = rows.dist2(w, l);
      simplex.push(landmark);
      if (sc.find(simplex.data(), simplex.size()) != SimplexStore::kAbsent) {
        will_be_active = add_all_faces_of_dimension(dim - 1, alpha2, norelax_dist2,
                                                    w, l + 1, simplex, sc, rows,
                                                    facet) ||
                         will_be_active;
      }
      simplex.pop(landmark);
      // If norelax_dist is infinity, change to first omitted distance
      if (d <= norelax_dist2) norelax_dist2 = d;
    }
  } else if (dim == 0) {
    for (; rows.has(w, l) && rows.dist2(w, l) - alpha2 <= norelax_dist2; ++l) {
      const int landmark = rows.id(w, l);
      const double d = rows.dist2(w, l);
      simplex.push(landmark);
      double filtration_value = 0;
      // if norelax_dist is infinite, relaxation is 0.
      if (d > norelax_dist2) filtration_value = d - norelax_dist2;
      if (all_faces_in(simplex, &filtration_value, sc, facet)) {
        will_be_active = true;
        sc.insert_simplex(simplex.data(), simplex.size(), filtration_value);
      }
      simplex.pop(landmark);
      // If norelax_dist is infinity, change to first omitted distance
      // (note the strict `<` here vs `<=` above — GUDHI's asymmetry, kept).
      if (d < norelax_dist2) norelax_dist2 = d;
    }
  }
  return will_be_active;
}

// gudhi/Witness_complex.h :: Witness_complex::create_complex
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
  const std::size_t limit_dimension = static_cast<std::size_t>(max_simplex_dimension);

  SimplexStore complex(num_landmarks);

  // GUDHI keeps the still-witnessing witnesses in a std::list and erases in
  // place, which preserves the relative order of the survivors across rounds;
  // compacting a vector does the same.
  std::vector<std::size_t> active_witnesses(rows.num_witnesses());
  for (std::size_t w = 0; w < active_witnesses.size(); ++w) active_witnesses[w] = w;

  WorkingSimplex simplex;
  std::vector<int> facet;
  std::size_t k = 0;  // current dimension in iterative construction
  while (!active_witnesses.empty() && k <= limit_dimension) {
    std::size_t kept = 0;
    for (const std::size_t w : active_witnesses) {
      const bool ok = add_all_faces_of_dimension(
          static_cast<int>(k), max_alpha_square,
          std::numeric_limits<double>::infinity(), w, 0, simplex, complex, rows, facet);
      if (ok) active_witnesses[kept++] = w;
    }
    active_witnesses.resize(kept);
    ++k;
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
//
// gudhi/Witness_complex.h :: Witness_complex::create_complex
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
//
// Replaces Gudhi::subsampling::choose_n_farthest_points +
// Gudhi::witness_complex::Euclidean_witness_complex<CGAL::Epick_d<...>>.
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
  // Same order of refusals as the transcribed create_complex, before any work.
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

  // starting_point = 0 (rather than GUDHI's random_starting_point) keeps
  // landmark selection reproducible for identical input.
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
