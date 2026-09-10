// Fast zigzag persistence by conversion to a standard (non-zigzag) filtration.
//
// Clean-room implementation of the FastZigzag conversion of
//
//   Tamal K. Dey and Tao Hou, "Fast Computation of Zigzag Persistence",
//   ESA 2022, LIPIcs vol. 244, 43:1-43:15, DOI 10.4230/LIPIcs.ESA.2022.43,
//   arXiv:2204.11080 (the paper is CC BY 4.0; the authors' own FZZ code is
//   not redistributable and was not consulted -- see docs/ZIGZAG_BACKEND.md).
//
// written against this package's own zigzag input contract (cells identified
// by integer ids, boundaries given explicitly) rather than against vertex
// sets. Nothing here is copied from FZZ, from Dionysus, or from any other
// implementation; the classification of the four interval types in
// `read_back_pair` below was derived from the paper and verified against
// GUDHI's own documented example (see test/native/test_zigzag_fast.cpp).
//
// -------------------------------------------------------------------------
// WHAT THE CONVERSION IS
// -------------------------------------------------------------------------
//
// Input: a zigzag filtration given as a sequence of N operations,
//
//     K_0  <->  K_1  <->  ...  <->  K_{N-1}
//
// where operation t is either an insertion of a cell or a removal of one.
//
// Step 1 -- NON-REPETITIVE (paper, Section 3, step 1). "We call F
// non-repetitive if whenever a cell sigma is deleted from F, the cell sigma is
// never added again." A cell id that is inserted, removed and inserted again
// becomes two distinct *copies*. Each copy c has a birth operation b(c), a
// death operation d(c) (or +infinity if it is never removed), and a boundary
// that names the copies of its faces that are live at b(c). The result is a
// Delta-complex: two copies can carry the same vertex set, which is exactly
// why this path cannot reuse the simplex-tree reducer behind
// `computePersistence`.
//
// Step 2 -- CONE / EXTENDED PERSISTENCE. Build one ordinary filtration of
// 1 + 2*M cells (M = number of copies) over an apex vertex w:
//
//     position 0            {w}
//     positions 1..M        the base copies, in increasing b(c)
//     positions M+1..2M     the cone cells w*c, in DECREASING d(c)
//
// with boundaries
//
//     d({w})    = 0
//     d(c)      = sum of the live face copies of c            (unchanged)
//     d(w*c)    = c + w                     if dim c == 0
//     d(w*c)    = c + sum over faces t of c of (w*t)   otherwise
//
// This is the up-down/extended-persistence filtration of the cone: everything
// goes up in birth order, then everything comes down in reverse death order.
// The final complex is a cone, hence contractible, so every cell except {w}
// is paired.
//
// Ordering is a valid filtration order:
//   * births are distinct operation indices, and in a valid zigzag a face is
//     inserted before its cofaces, so the base block is a filtration;
//   * deaths are distinct operation indices, and a face t of c is removed no
//     earlier than c (removing it earlier would leave a coface dangling), so
//     d(t) >= d(c) and w*t precedes w*c in decreasing-death order. Ties happen
//     only among cells that are never removed (d = +infinity), and those are
//     ordered by dimension ascending, which again puts w*t before w*c;
//   * every d(w*c) also contains c, which lives in the earlier base block, and
//     possibly {w} at position 0.
//
// Step 3 -- Z/2 REDUCTION of that boundary matrix (see `Reducer` below).
//
// Step 4 -- READ BACK. See `read_back_pair`.
//
// -------------------------------------------------------------------------
// THE READ-BACK RULE
// -------------------------------------------------------------------------
//
// Give every cell of the cone filtration a *value*: a base copy c carries
// b(c), a cone cell w*c carries d(c) (+infinity if c is never removed), and
// {w} carries -infinity. Both b and d are operation indices into the caller's
// input array, so a value is directly an operation index.
//
// Let (i, j) be a persistence pair of the reduced matrix, i the creator
// (i < j). Write v(i), v(j) for their values. Then the zigzag bar is
//
//     birth = min(v(i), v(j))
//     death = max(v(i), v(j))
//     dim   = dim(cell i)       if v(i) <= v(j)
//             dim(cell i) - 1   otherwise
//
// and the pair is discarded when birth is +infinity.
//
// That single rule is the four interval types of extended persistence, which
// are the four zigzag interval types of the paper (closed-closed,
// closed-open, open-closed, open-open):
//
//   both cells in the base block   -> v(i) < v(j): a class created by the
//       insertion at v(i) and destroyed by the insertion at v(j). Dimension
//       is that of cell i, which is the cell whose insertion created it.
//       (Ordinary pair; closed-open interval.)
//
//   cell i in the base block, w*c in the cone block, v(i) <= v(j): a class
//       created by the insertion at v(i) and destroyed by the *removal* at
//       v(j). (Extended pair; closed-closed interval.)
//
//   cell i in the base block, w*c in the cone block, v(i) > v(j): a class
//       created by the *removal* at v(j) and destroyed by the insertion at
//       v(i). Removing a p-cell can create a (p-1)-class and inserting a
//       p-cell can destroy one, so the dimension drops by one.
//       (Extended pair the other way round; open-open interval.)
//
//   both cells in the cone block   -> v(i) >= v(j): a class created by the
//       removal at v(j) and destroyed by the removal at v(i). Cell i is
//       w*sigma with dim(w*sigma) = dim(sigma) + 1, and removing sigma
//       destroys a dim(sigma)-class, so again the dimension drops by one.
//       (Relative pair; open-closed interval.)
//
// Ties are impossible except at +infinity: a base value is the index of an
// insertion, a finite cone value is the index of a removal, and one operation
// is one or the other, so two finite values are never equal. Two +infinity
// values mean a relative pair among cells that are never removed; those carry
// no zigzag interval and are the pairs the rule discards.
//
// The output convention matches the shipped GUDHI backend exactly: birth and
// death are operation indices into the input array counting insertions and
// removals alike from 0, death < 0 marks an essential bar, and zero-length
// bars (impossible here, since birth != death always) would be reported.
//
// -------------------------------------------------------------------------
// WHAT IS AND IS NOT PRESERVED
// -------------------------------------------------------------------------
//
//   * Preserved: the whole zigzag barcode over Z/2, in the input's own
//     operation indices, in every dimension, essential bars included.
//   * Preserved: boundary ids may be given in any order (they are sorted).
//   * Preserved: a cell id may be removed and inserted again; the two spells
//     become distinct copies, which is the point of step 1.
//   * Not preserved: representative cycles. The conversion pairs cells of the
//     cone, not of the input complex; recovering representatives needs the
//     apex machinery of arXiv:2502.17704 and is not implemented.
//   * Not preserved: coefficient fields other than Z/2 (as with the shipped
//     GUDHI backend).
//   * A boundary id that is not live when its coface is inserted is skipped,
//     which mirrors the shipped backend's behaviour on the same (invalid)
//     input rather than diagnosing it.
#ifndef TDA_GEOM_ZIGZAG_FAST_HPP
#define TDA_GEOM_ZIGZAG_FAST_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace tda_zigzag_fast {

/// One bar of the zigzag barcode, in operation-index form.
/// `death_index < 0` marks an essential bar.
struct Bar {
  int dimension;
  int birth_index;
  int death_index;
};

using Index = std::uint32_t;

/// "No such column / no such pivot".
inline constexpr Index kNone = std::numeric_limits<Index>::max();

/// Value of a cell that is never removed.
inline constexpr long long kInfinite = std::numeric_limits<long long>::max();

namespace detail {

/// One spell of one cell id: alive from operation `birth` until `death`.
struct Copy {
  int dimension;
  int birth;
  int death;      // -1 while still alive at the end of the sequence
  Index bnd_begin;
  Index bnd_len;
};

constexpr int kNeverRemoved = -1;

/// x <- x XOR y, both sorted ascending and duplicate-free. `scratch` is reused
/// across calls so the reduction does not allocate per column addition.
inline void symmetric_difference(std::vector<Index>& x,
                                 const std::vector<Index>& y,
                                 std::vector<Index>& scratch) {
  scratch.clear();
  scratch.reserve(x.size() + y.size());
  std::size_t a = 0;
  std::size_t b = 0;
  while (a < x.size() && b < y.size()) {
    if (x[a] < y[b]) {
      scratch.push_back(x[a++]);
    } else if (y[b] < x[a]) {
      scratch.push_back(y[b++]);
    } else {
      ++a;
      ++b;
    }
  }
  while (a < x.size()) scratch.push_back(x[a++]);
  while (b < y.size()) scratch.push_back(y[b++]);
  x.swap(scratch);
}

/// The cone filtration of a zigzag operation sequence, plus its Z/2 reduction.
class Cone {
 public:
  /// Number of copies (spells) the operation sequence produced.
  Index copies() const { return static_cast<Index>(copies_.size()); }

  /// Number of cells in the cone filtration: 1 + 2 * copies().
  Index size() const { return 1 + 2 * copies(); }

  /// Step 1: split every cell id into its spells.
  template <class Op>
  void build_copies(const std::vector<Op>& ops) {
    const std::size_t nops = ops.size();
    copies_.reserve(nops);
    boundaries_.reserve(nops * 3);
    removed_at_.assign(nops, kNone);

    std::unordered_map<int, Index> live;
    live.reserve(nops * 2);

    for (std::size_t t = 0; t < nops; ++t) {
      const Op& op = ops[t];
      if (op.op_type == 0) {
        const Index begin = static_cast<Index>(boundaries_.size());
        for (int face_id : op.boundary) {
          const auto it = live.find(face_id);
          if (it != live.end()) boundaries_.push_back(it->second);
        }
        Copy c;
        c.dimension = op.dimension;
        c.birth = static_cast<int>(t);
        c.death = kNeverRemoved;
        c.bnd_begin = begin;
        c.bnd_len = static_cast<Index>(boundaries_.size() - begin);
        // Face copy indices come from the caller in arbitrary order; the
        // reduction needs sorted columns.
        std::sort(boundaries_.begin() + begin, boundaries_.end());
        live[op.cell_id] = static_cast<Index>(copies_.size());
        copies_.push_back(c);
        if (c.dimension > max_dim_) max_dim_ = c.dimension;
      } else {
        const auto it = live.find(op.cell_id);
        if (it != live.end()) {
          copies_[it->second].death = static_cast<int>(t);
          removed_at_[t] = it->second;
          live.erase(it);
        }
      }
    }
  }

  /// Step 2: order the cone block and index the filtration.
  void order() {
    const Index m = copies();
    cone_rank_.assign(m, kNone);
    cone_copy_.assign(m, kNone);

    // Never-removed cells first (value +infinity), by dimension ascending so a
    // cone cell always follows the cone cells of its faces.
    Index r = 0;
    for (int d = 0; d <= max_dim_; ++d) {
      for (Index c = 0; c < m; ++c) {
        if (copies_[c].death == kNeverRemoved && copies_[c].dimension == d) {
          cone_rank_[c] = r;
          cone_copy_[r] = c;
          ++r;
        }
      }
    }
    // Then the removed cells in decreasing removal operation, which is just the
    // operation sequence read backwards.
    for (std::size_t t = removed_at_.size(); t-- > 0;) {
      const Index c = removed_at_[t];
      if (c != kNone) {
        cone_rank_[c] = r;
        cone_copy_[r] = c;
        ++r;
      }
    }
  }

  int dimension_of(Index p) const {
    if (p == 0) return 0;
    const Index m = copies();
    if (p <= m) return copies_[p - 1].dimension;
    return copies_[cone_copy_[p - 1 - m]].dimension + 1;
  }

  long long value_of(Index p) const {
    const Index m = copies();
    if (p == 0) return std::numeric_limits<long long>::min();
    if (p <= m) return copies_[p - 1].birth;
    const Copy& c = copies_[cone_copy_[p - 1 - m]];
    return c.death == kNeverRemoved ? kInfinite : static_cast<long long>(c.death);
  }

  /// Boundary of the cell at position `p`, sorted ascending, over Z/2.
  void boundary(Index p, std::vector<Index>& out) const {
    out.clear();
    if (p == 0) return;  // the apex
    const Index m = copies();
    if (p <= m) {
      const Copy& c = copies_[p - 1];
      out.reserve(c.bnd_len);
      for (Index k = 0; k < c.bnd_len; ++k) {
        out.push_back(1 + boundaries_[c.bnd_begin + k]);  // base copy position
      }
      return;  // already sorted: face copy indices were sorted at build time
    }
    // Cone cell w*c: d(w*c) = c + w        (dim c == 0)
    //                        = c + sum w*t (otherwise)
    const Index ci = cone_copy_[p - 1 - m];
    const Copy& c = copies_[ci];
    if (c.dimension == 0) {
      out.push_back(0);          // the apex {w}
      out.push_back(1 + ci);     // the base copy
      return;
    }
    out.reserve(c.bnd_len + 1);
    out.push_back(1 + ci);       // the base copy, always the smallest position
    const std::size_t cone_begin = out.size();
    for (Index k = 0; k < c.bnd_len; ++k) {
      out.push_back(1 + m + cone_rank_[boundaries_[c.bnd_begin + k]]);
    }
    std::sort(out.begin() + static_cast<std::ptrdiff_t>(cone_begin), out.end());
  }

  int max_cell_dimension() const { return max_dim_ + 1; }
  int max_copy_dimension() const { return max_dim_; }

  /// Positions of the cells of dimension `d`, ascending.
  std::vector<std::vector<Index>> by_dimension() const {
    const Index m = copies();
    std::vector<std::vector<Index>> buckets(static_cast<std::size_t>(max_dim_) + 2);
    buckets[0].push_back(0);
    for (Index c = 0; c < m; ++c) buckets[copies_[c].dimension].push_back(1 + c);
    for (Index r = 0; r < m; ++r) {
      buckets[copies_[cone_copy_[r]].dimension + 1].push_back(1 + m + r);
    }
    return buckets;
  }

 private:
  std::vector<Copy> copies_;
  std::vector<Index> boundaries_;   // pool of face copy indices
  std::vector<Index> removed_at_;   // operation index -> copy removed there
  std::vector<Index> cone_rank_;    // copy -> its rank inside the cone block
  std::vector<Index> cone_copy_;    // rank inside the cone block -> copy
  int max_dim_ = 0;
};

/// Standard Z/2 boundary-matrix reduction with the twist (clearing)
/// optimisation of Chen and Kerber, "Persistent homology computation with a
/// twist", EuroCG 2011: columns are reduced by decreasing dimension, and the
/// column of a cell already known to be a creator is skipped, since its
/// reduced form is zero. Columns are sorted index vectors; a column addition
/// is one merge. Only the columns of the dimension being reduced are held, so
/// peak memory is the largest single dimension rather than the whole matrix.
class Reducer {
 public:
  explicit Reducer(Index n) : pairs_(n, kNone), pivot_(n, kNone), cleared_(n, 0), columns_(n) {}

  void reduce(const Cone& cone, const std::vector<std::vector<Index>>& by_dim) {
    std::vector<Index> column;
    std::vector<Index> scratch;
    for (int d = static_cast<int>(by_dim.size()) - 1; d >= 1; --d) {
      for (const Index p : by_dim[static_cast<std::size_t>(d)]) {
        if (cleared_[p]) continue;  // a creator: its reduced column is zero
        cone.boundary(p, column);
        while (!column.empty()) {
          const Index low = column.back();
          const Index owner = pivot_[low];
          if (owner == kNone) break;
          symmetric_difference(column, columns_[owner], scratch);
        }
        if (!column.empty()) {
          const Index low = column.back();
          pivot_[low] = p;
          pairs_[low] = p;
          pairs_[p] = low;
          cleared_[low] = 1;
          columns_[p] = std::move(column);
        }
      }
      // Column additions never cross dimensions, so nothing from this
      // dimension is needed again.
      for (const Index p : by_dim[static_cast<std::size_t>(d)]) {
        std::vector<Index>().swap(columns_[p]);
      }
    }
  }

  Index pair(Index i) const { return pairs_[i]; }

 private:
  std::vector<Index> pairs_;
  std::vector<Index> pivot_;
  std::vector<char> cleared_;
  std::vector<std::vector<Index>> columns_;
};

}  // namespace detail

/// Zigzag persistence of `ops` in operation-index form.
///
/// `Op` must expose `op_type` (0 = insert, 1 = remove), `cell_id`,
/// `boundary` (a range of cell ids) and `dimension`. The contract, the
/// conventions and the mathematics are documented at the top of this file.
template <class Op>
std::vector<Bar> compute(const std::vector<Op>& ops) {
  std::vector<Bar> bars;
  if (ops.empty()) return bars;

  detail::Cone cone;
  cone.build_copies(ops);
  if (cone.copies() == 0) return bars;
  cone.order();

  const Index n = cone.size();
  const auto by_dim = cone.by_dimension();

  detail::Reducer reducer(n);
  reducer.reduce(cone, by_dim);

  // Position 0 is the apex. The cone is contractible, so the apex carries the
  // one class that never dies and is never paired; every other cell is.
  for (Index i = 1; i < n; ++i) {
    const Index j = reducer.pair(i);
    if (j == kNone || j < i) continue;  // unpaired, or already seen as (j, i)

    const long long vi = cone.value_of(i);
    const long long vj = cone.value_of(j);

    long long birth;
    long long death;
    int dimension;
    if (vi <= vj) {
      birth = vi;
      death = vj;
      dimension = cone.dimension_of(i);
    } else {
      birth = vj;
      death = vi;
      dimension = cone.dimension_of(i) - 1;
    }
    if (birth == kInfinite) continue;  // relative pair among never-removed cells

    Bar bar;
    bar.dimension = dimension;
    bar.birth_index = static_cast<int>(birth);
    bar.death_index = (death == kInfinite) ? -1 : static_cast<int>(death);
    bars.push_back(bar);
  }
  return bars;
}

}  // namespace tda_zigzag_fast

#endif  // TDA_GEOM_ZIGZAG_FAST_HPP
