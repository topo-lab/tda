// Fast zigzag persistence by conversion to a standard (non-zigzag) filtration.
//
// A NATIVE-TEST ORACLE, NOT PART OF THE MODULE (since 2026-10-11): the module's
// zigzag engine is this file's Rust port, rust/tda-core/src/zigzag.rs (the
// same bars, in the same order, with the same error texts). This file (until
// then src/geom/zigzag_fast.hpp) stays here for one release as the oracle of
// test_zigzag_fast.cpp; nothing in src/ includes it.
//
// The FastZigzag conversion of
//
//   Tamal K. Dey and Tao Hou, "Fast Computation of Zigzag Persistence",
//   ESA 2022, LIPIcs vol. 244, 43:1-43:15, DOI 10.4230/LIPIcs.ESA.2022.43,
//   arXiv:2204.11080 (the paper is CC BY 4.0; the authors' own FZZ code is
//   not redistributable and was not consulted -- see docs/ZIGZAG_BACKEND.md),
//
// written from the paper, after reading Dionysus 2's zigzag-cone.h (BSD-3)
// as prior art, against this package's own zigzag input contract (cells
// identified by integer ids, boundaries given explicitly) rather than against
// vertex sets. The read-back follows zigzag-cone.h's value convention; no
// code is copied from it, from FZZ or from any other implementation. The
// classification of the four interval types in the read-back loop of
// `compute` below was verified against GUDHI's own documented example (see
// test/native/test_zigzag_fast.cpp) and against Dionysus 2's zigzag output
// (test/python_zigzag.test.mjs).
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
// `persistence`.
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
// Step 3 -- Z/2 PERSISTENCE of that filtration, by the cohomology reduction
// of twist_persistence.hpp (coboundary columns youngest first, with
// clearing; dimension 0 by the elder rule), which gives the pairs of the index
// filtration and the cells of each pair. Measured natively on the sliding-
// window zigzags of benchmarks/python_comparison (16,616 and 212,698
// operations): 1.8 and 106 ms, against 29 and 687 ms for the homology
// reduction with the twist that this file used before 2026-10-05 and 26 and
// 958 ms for GUDHI's Zigzag_persistence; the top-dimensional cone block that
// needs 74-1228 column additions per column in homology (docs/ZIGZAG_BACKEND.md)
// is never reduced in cohomology.
//
// Step 4 -- READ BACK. See the rule below and the loop in `compute`.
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
// The output convention (the one GUDHI's zigzag backend had, kept): birth and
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
//   * The input must describe a zigzag of cell complexes, and anything else
//     is refused with std::invalid_argument naming the operation (since
//     2026-10-05; the face was skipped before, and GUDHI's backend read such
//     input some other way): every face of an inserted cell is in the complex
//     at that moment and has one dimension less, listed once; a vertex has no
//     face, an edge exactly two, every other cell at least one; a cell is not
//     inserted while it is in the complex, nor removed while it is not or
//     while one of its cofaces is.
#ifndef TDA_GEOM_ZIGZAG_FAST_HPP
#define TDA_GEOM_ZIGZAG_FAST_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "twist_persistence.hpp"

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

/// The cone filtration of a zigzag operation sequence.
class Cone {
 public:
  /// Number of copies (spells) the operation sequence produced.
  Index copies() const { return static_cast<Index>(copies_.size()); }

  /// Number of cells in the cone filtration: 1 + 2 * copies().
  Index size() const { return 1 + 2 * copies(); }

  /// Step 1: split every cell id into its spells, checking the input
  /// contract (see the top of this file).
  template <class Op>
  void build_copies(const std::vector<Op>& ops) {
    const std::size_t nops = ops.size();
    copies_.reserve(nops);
    boundaries_.reserve(nops * 3);
    removed_at_.assign(nops, kNone);
    live_cofaces_.reserve(nops);

    std::unordered_map<int, Index> live;
    live.reserve(nops * 2);
    const auto refuse = [](std::size_t t, const std::string& what) {
      throw std::invalid_argument("zigzag: operation " + std::to_string(t) + " " + what);
    };

    for (std::size_t t = 0; t < nops; ++t) {
      const Op& op = ops[t];
      if (op.op_type == 0) {
        const int dim = op.dimension;
        if (dim < 0) {
          refuse(t, "inserts cell " + std::to_string(op.cell_id) + " of dimension " + std::to_string(dim));
        }
        if (live.count(op.cell_id) != 0) {
          refuse(t, "inserts cell " + std::to_string(op.cell_id) + ", which is already in the complex");
        }
        const std::size_t faces = op.boundary.size();
        if (dim == 0 && faces != 0) {
          refuse(t, "inserts the vertex " + std::to_string(op.cell_id) + " with faces");
        }
        if (dim == 1 && faces != 2) {
          refuse(t, "inserts the edge " + std::to_string(op.cell_id) + " with " + std::to_string(faces) +
                        (faces == 1 ? " face" : " faces") + "; an edge has two vertices");
        }
        if (dim >= 2 && faces == 0) {
          refuse(t, "inserts cell " + std::to_string(op.cell_id) + " of dimension " + std::to_string(dim) +
                        " with no face");
        }
        const Index begin = static_cast<Index>(boundaries_.size());
        for (int face_id : op.boundary) {
          const auto it = live.find(face_id);
          if (it == live.end()) {
            refuse(t, "inserts cell " + std::to_string(op.cell_id) + " with the face " + std::to_string(face_id) +
                          ", which is not in the complex");
          }
          const int face_dim = copies_[it->second].dimension;
          if (face_dim != dim - 1) {
            refuse(t, "inserts cell " + std::to_string(op.cell_id) + " of dimension " + std::to_string(dim) +
                          " with the face " + std::to_string(face_id) + " of dimension " +
                          std::to_string(face_dim));
          }
          boundaries_.push_back(it->second);
        }
        // Face copy indices come from the caller in arbitrary order; the
        // boundary is read sorted.
        std::sort(boundaries_.begin() + begin, boundaries_.end());
        for (std::size_t k = begin + 1; k < boundaries_.size(); ++k) {
          if (boundaries_[k] == boundaries_[k - 1]) {
            refuse(t, "inserts cell " + std::to_string(op.cell_id) + ", which lists the face " +
                          std::to_string(ops[copies_[boundaries_[k]].birth].cell_id) + " twice");
          }
        }
        for (std::size_t k = begin; k < boundaries_.size(); ++k) ++live_cofaces_[boundaries_[k]];
        Copy c;
        c.dimension = dim;
        c.birth = static_cast<int>(t);
        c.death = kNeverRemoved;
        c.bnd_begin = begin;
        c.bnd_len = static_cast<Index>(boundaries_.size() - begin);
        live[op.cell_id] = static_cast<Index>(copies_.size());
        copies_.push_back(c);
        live_cofaces_.push_back(0);
        if (c.dimension > max_dim_) max_dim_ = c.dimension;
      } else {
        const auto it = live.find(op.cell_id);
        if (it == live.end()) {
          refuse(t, "removes cell " + std::to_string(op.cell_id) + ", which is not in the complex");
        }
        const Index c = it->second;
        if (live_cofaces_[c] != 0) {
          // Name one coface: the latest inserted one still in the complex.
          int coface = -1;
          for (Index k = static_cast<Index>(copies_.size()); k-- > 0 && coface < 0;) {
            const Copy& other = copies_[k];
            if (other.death != kNeverRemoved) continue;
            for (Index j = 0; j < other.bnd_len; ++j) {
              if (boundaries_[other.bnd_begin + j] == c) coface = ops[std::size_t(other.birth)].cell_id;
            }
          }
          refuse(t, "removes cell " + std::to_string(op.cell_id) + " while its coface " + std::to_string(coface) +
                        " is still in the complex");
        }
        const Copy& removed = copies_[c];
        for (Index j = 0; j < removed.bnd_len; ++j) --live_cofaces_[boundaries_[removed.bnd_begin + j]];
        copies_[c].death = static_cast<int>(t);
        removed_at_[t] = c;
        live.erase(it);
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

  /// The longest boundary in the cone filtration (a cone cell has one face
  /// more than its base cell).
  int max_boundary_size() const {
    Index m = 2;
    for (const Copy& c : copies_) m = std::max<Index>(m, c.bnd_len + 1);
    return static_cast<int>(m);
  }

 private:
  std::vector<Copy> copies_;
  std::vector<Index> live_cofaces_; // copy -> number of its cofaces in the complex
  std::vector<Index> boundaries_;   // pool of face copy indices
  std::vector<Index> removed_at_;   // operation index -> copy removed there
  std::vector<Index> cone_rank_;    // copy -> its rank inside the cone block
  std::vector<Index> cone_copy_;    // rank inside the cone block -> copy
  int max_dim_ = 0;
};

/// The cone filtration as twist_persistence.hpp reads a filtered
/// cell complex: a cell's value is its position, so the reduction pairs the
/// index filtration (the read-back below works on the cells of each pair).
class ConeView {
 public:
  explicit ConeView(const Cone& cone) : cone_(cone), max_boundary_(cone.max_boundary_size()) {}
  std::uint32_t size() const { return cone_.size(); }
  int dimension(std::uint32_t k) const { return cone_.dimension_of(k); }
  double value(std::uint32_t k) const { return static_cast<double>(k); }
  int max_boundary_size() const { return max_boundary_; }
  int boundary(std::uint32_t k, std::uint32_t* out) const {
    cone_.boundary(k, scratch_);
    std::copy(scratch_.begin(), scratch_.end(), out);
    return static_cast<int>(scratch_.size());
  }

 private:
  const Cone& cone_;
  int max_boundary_;
  mutable std::vector<Index> scratch_;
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

  // Position 0 is the apex. The cone is contractible, so the apex carries the
  // one class that never dies and is never paired; every other cell is.
  const detail::ConeView view(cone);
  for (const tdageom::DiagramPair& pair : tdageom::persistence_diagram_cohomology(view, 2)) {
    if (pair.death_simplex == tdageom::kNoSimplex) continue;  // the apex
    const Index i = pair.birth_simplex;
    const Index j = pair.death_simplex;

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
