//! C ABI over [`tda_core::min_persistence`]: the `minPersistence` filter of
//! the diagrams the wrapper builds (src/diagram_of.ts). The representatives'
//! filter is applied inside [`crate::tda_rips_reps_points`] and
//! [`crate::tda_rips_reps_matrix`].

use crate::{input, ok, TdaResult};
use tda_core::min_persistence::long_pairs;

/// The pairs of `(flat, len)` (`[dim, birth, death, ...]`) with `death -
/// birth > min_persistence` or `death = +inf`, in order.
///
/// # Safety
/// `(flat, len)` as for [`input`].
#[no_mangle]
pub unsafe extern "C" fn tda_long_pairs(
    flat: *const f64,
    len: usize,
    min_persistence: f64,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let flat = unsafe { input(flat, len) };
    ok(long_pairs(flat, min_persistence))
}
