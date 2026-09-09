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

}  // namespace tda_ripser
