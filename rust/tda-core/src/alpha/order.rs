//! The filtration order of a bulk filtration: by value (`-0` equal to `+0`), then
//! by dimension, then lexicographically on the increasing vertex lists. That
//! is a total order, so the result does not depend on how ties arrive.

use super::{Filtration, FiltrationOrder};
use crate::sort::sorted_by_words;
use crate::Error;

/// Monotone map from doubles to unsigned keys, with `-0` and `+0` equal.
/// NaN has no place in it; callers refuse NaN first.
#[inline]
pub(crate) fn order_key(v: f64) -> u64 {
    crate::sort::f64_key(v)
}

pub(super) fn too_many() -> Error {
    Error::TooLarge("weighted alpha complex: too many simplices to index in 32 bits".into())
}

pub(super) fn nan_values(nan_count: usize) -> Error {
    Error::InvalidInput(format!(
        "weighted alpha complex: {nan_count} filtration value(s) are NaN (the power-sphere arithmetic overflowed: \
         weights or squared coordinates beyond the range of a double), so the complex has no filtration order"
    ))
}

/// The id bases: `base[d]` is the id of simplex 0 of dimension `d`,
/// `base[4]` the number of ids. Refuses 2^32 - 1 ids or more.
pub(super) fn bases(counts: [usize; 4]) -> Result<[u32; 5], Error> {
    let mut base = [0u32; 5];
    let mut total = 0u64;
    for d in 0..4 {
        base[d] = total as u32;
        total += counts[d] as u64;
        if total >= u64::from(FiltrationOrder::ABSENT) {
            return Err(too_many());
        }
    }
    base[4] = total as u32;
    Ok(base)
}

/// The documented filtration order of the simplices of `f` valued
/// `<= max_value`, of dimension `<= max_dimension`. Refuses a NaN value
/// among them (there is then no such order). The ids and bases stay those
/// of the whole filtration.
pub fn filtration_order(
    f: &Filtration,
    max_value: f64,
    max_dimension: usize,
) -> Result<FiltrationOrder, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(6);
    let base = bases(std::array::from_fn(|d| f.count(d)))?;
    let dimensions = (f.dimension + 1) as usize;
    let values = &f.values[..dimensions.min(max_dimension.saturating_add(1))];
    let order = ids_in_order(&base, values, max_value, Some(&f.simplices))?;
    let rank = ranks(base[4] as usize, &order);
    Ok(FiltrationOrder { base, order, rank })
}

/// The ids of the simplices with the values `values` (by dimension), but those
/// above `max_value`, by value and, where it is equal, by dimension and by the
/// vertex tuples, the rows of `labels`; without these by the ids.
pub(super) fn ids_in_order(
    base: &[u32; 5],
    values: &[Vec<f64>],
    max_value: f64,
    labels: Option<&[Vec<u32>; 4]>,
) -> Result<Vec<u32>, Error> {
    let (mut nan, mut count) = (0, 0);
    for &v in values.iter().flatten() {
        nan += usize::from(v.is_nan());
        count += usize::from(!(v > max_value));
    }
    if nan > 0 {
        return Err(nan_values(nan));
    }
    let kept = values.iter().zip(base).flat_map(|(values, &first)| {
        let kept = values.iter().zip(first..);
        let kept = kept.filter(|&(&v, _)| !(v > max_value));
        kept.map(|(&v, id)| (id, order_key(v)))
    });
    let key = |id: u32| {
        let (d, i) = FiltrationOrder::locate_in(base, id);
        order_key(values[d][i])
    };
    // (Rows that ascend as they are listed have their order in the ids.)
    let ascend = |(rows, width): (&Vec<u32>, usize)| rows.chunks_exact(width).is_sorted();
    let labels = labels.filter(|labels| !labels.iter().zip(1..).all(ascend));
    let word = |id: u32, k: usize| labels.map_or(0, |labels| tuple_word(base, labels, id, k));
    let words = labels.map_or(0, |_| 3);
    Ok(sorted_by_words(kept, count, key, words, &word))
}

/// Three words that sort like the dimension of a simplex and then its vertex
/// tuple, a row of `labels`.
fn tuple_word(base: &[u32; 5], labels: &[Vec<u32>; 4], id: u32, k: usize) -> u64 {
    let (d, i) = FiltrationOrder::locate_in(base, id);
    let row = &labels[d][i * (d + 1)..][..d + 1];
    let vertex = |j: usize| u64::from(row.get(j).copied().unwrap_or(0));
    match k {
        0 => d as u64,
        k => vertex(2 * k - 2) << 32 | vertex(2 * k - 1),
    }
}

/// Invert a kept permutation, leaving all excluded simplices marked absent.
pub(super) fn ranks(total: usize, ids: &[u32]) -> Vec<u32> {
    let mut rank = memory_phase::capacity_repeat!(FiltrationOrder::ABSENT, total, (total) as u64);
    for (r, &id) in ids.iter().enumerate() {
        rank[id as usize] = r as u32;
    }
    rank
}

#[test]
fn rank_contracts() {
    let max = u32::MAX as usize;
    assert_eq!(bases([max - 2, 1, 0, 0]).unwrap()[4], u32::MAX - 1);
    assert!(matches!(bases([max-2,1,1,0]),Err(Error::TooLarge(m)) if m.contains("32 bits")));
    let mut f = Filtration {
        dimension: 0,
        ..Default::default()
    };
    f.simplices[0] = vec![2, 0, 1];
    f.values[0] = vec![-0., 0., -0.];
    let ordered = filtration_order(&f, 0., 0).unwrap();
    assert_eq!(ordered.order, [1, 2, 0]);
    assert_eq!(ordered.rank, [2, 0, 1]);
}

#[cfg(all(test, target_pointer_width = "64"))]
#[test]
fn filtration_id_contracts_count_the_entire_domain_before_filtering() {
    let mut f = Filtration {
        dimension: 0,
        ..Filtration::default()
    };
    f.simplices[0] = vec![0; u32::MAX as usize];
    assert_eq!(filtration_order(&f, 0., 0).unwrap_err(), too_many());
    assert_eq!(super::ordered_bulk(f, 0., 0).unwrap_err(), too_many());
    assert_eq!(
        filtration_order(&Filtration::default(), 0., 3).unwrap(),
        FiltrationOrder::default()
    );
}
