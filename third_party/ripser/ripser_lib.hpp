#pragma once

// Public C++ API for the Ripser library embed used by tda-wasm.
// Implementation lives in ripser.cpp compiled with -DRIPSER_AS_LIB.

#include <vector>

namespace tda_ripser {

struct PersistencePair {
  int dimension;
  double birth;
  double death;
};

/// A finite persistence pair together with a representative CYCLE: a chain of
/// `dimension`-simplices whose boundary is zero, every simplex of which is
/// present at `birth` (and at least one of which has diameter exactly
/// `birth`). Essential (infinite) classes get no representative.
struct RepresentativeCycle {
  int dimension;
  double birth;
  double death;
  /// One entry per simplex: its vertex indices, ascending. Each has
  /// `dimension + 1` entries.
  std::vector<std::vector<int>> simplices;
  /// Field coefficient per simplex, normalized to (-modulus/2, modulus/2].
  /// Always 1 for modulus 2.
  std::vector<int> coefficients;
};

/// Whole diagram plus representatives for the requested dimensions.
struct RepresentativesResult {
  /// Same pairs, in the same order, as the pairs-only entry points.
  std::vector<PersistencePair> pairs;
  /// Finite pairs of the requested dimensions only.
  std::vector<RepresentativeCycle> representatives;
};

/// Vietoris–Rips persistence from a flat row-major point cloud
/// `[x0,y0,..., x1,y1,...]`. Does not materialize a simplex tree.
///
/// @param max_dim Homology dimension upper bound (Ripser `--dim`).
/// @param threshold Diameter threshold; `+infinity` selects Ripser's
///        enclosing-radius default.
/// @param modulus Prime field characteristic in [2, 251] (requires
///        USE_COEFFICIENTS in the Ripser TU).
std::vector<PersistencePair> compute_rips_persistence_from_points(
    const std::vector<double>& points,
    int dimension,
    int max_dim,
    double threshold,
    int modulus);

/// Same as above from a dense `num_points * num_points` distance matrix
/// (row-major, zeros on the diagonal). Only the lower triangle is consumed.
std::vector<PersistencePair> compute_rips_persistence_from_distance_matrix(
    const std::vector<double>& distance_matrix,
    int num_points,
    int max_dim,
    double threshold,
    int modulus);

/// As `compute_rips_persistence_from_points`, plus representative cycles for
/// every finite pair whose dimension is listed in `representative_dims`.
/// Dimensions outside [0, max_dim] are ignored. Costs a second, homology-side
/// matrix reduction per requested dimension — see docs/RIPSER.md.
RepresentativesResult compute_rips_representatives_from_points(
    const std::vector<double>& points,
    int dimension,
    int max_dim,
    double threshold,
    int modulus,
    const std::vector<int>& representative_dims);

/// Same, from a dense `num_points * num_points` distance matrix.
RepresentativesResult compute_rips_representatives_from_distance_matrix(
    const std::vector<double>& distance_matrix,
    int num_points,
    int max_dim,
    double threshold,
    int modulus,
    const std::vector<int>& representative_dims);

}  // namespace tda_ripser
