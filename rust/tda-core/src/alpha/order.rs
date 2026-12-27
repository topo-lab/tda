//! The filtration order of a bulk filtration: by value (`-0` equal to `+0`), then
//! by dimension, then lexicographically on the increasing vertex lists. That
//! is a total order, so the result does not depend on how ties arrive.

use super::{Filtration, FiltrationOrder};
use crate::sort::{radix_sort_by_key, sort_tied};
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
    let total = base[4] as usize;
    let mut keys: Vec<u64> = memory_phase::capacity_vec!(total, (total) as u64);
    let mut ids: Vec<u32> = memory_phase::capacity_vec!(total, (total) as u64);
    let mut nan_count = 0usize;
    if f.dimension >= 0 {
        for d in 0..=(f.dimension as usize).min(max_dimension) {
            for (i, &v) in f.values[d].iter().enumerate() {
                if v > max_value {
                    continue;
                }
                if v.is_nan() {
                    nan_count += 1;
                    continue;
                }
                keys.push(order_key(v));
                ids.push(base[d] + i as u32);
            }
        }
    }
    if nan_count > 0 {
        return Err(nan_values(nan_count));
    }
    radix_sort_by_key(&mut keys, &mut ids);

    // Equal values: lower dimensions first, then lexicographic order on the
    // increasing vertex lists. The stable sort above left each run in
    // (dimension, vertex-tuple lexicographic) order, which is that order, so
    // the check below finds every run sorted unless a builder lists its
    // tuples otherwise.
    let locate = |id: u32| FiltrationOrder::locate_in(&base, id);
    let documented = |x: u32, y: u32| {
        let ((dx, ix), (dy, iy)) = (locate(x), locate(y));
        dx.cmp(&dy).then_with(|| {
            let a = &f.simplices[dx][ix * (dx + 1)..(ix + 1) * (dx + 1)];
            let b = &f.simplices[dy][iy * (dy + 1)..(iy + 1) * (dy + 1)];
            a.cmp(b)
        })
    };
    let mut a = 0;
    while a < keys.len() {
        let mut b = a + 1;
        while b < keys.len() && keys[b] == keys[a] {
            b += 1;
        }
        if b - a > 1 {
            let sorted = (a + 1..b).all(|r| documented(ids[r - 1], ids[r]).is_lt());
            if !sorted {
                sort_tied(&mut ids[a..b], 5, &|id, k| {
                    let (d, i) = locate(id);
                    match k {
                        0 => d as u64,
                        k if k > d + 1 => 0,
                        k => f.simplices[d][i * (d + 1) + k - 1].into(),
                    }
                });
            }
        }
        a = b;
    }

    drop(keys);
    let rank = ranks(total, &ids);
    Ok(FiltrationOrder {
        base,
        order: ids,
        rank,
    })
}

/// Puts simplices of one dimension that are sorted by value in the order of
/// their vertex tuples where the values are equal. `tuple` gives a number that
/// sorts like the tuple.
pub(super) fn sort_ties(list: &mut [u32], value: impl Fn(u32) -> f64, tuple: impl Fn(u32) -> u128) {
    for run in list.chunk_by_mut(|&a, &b| value(a) == value(b)) {
        // Most have one or a few.
        if run.len() > 32 {
            sort_tied(run, 2, &|i, k| (tuple(i) >> [64, 0][k]) as u64);
            continue;
        }
        for k in 1..run.len() {
            let (i, place) = (run[k], tuple(run[k]));
            let mut at = k;
            while at > 0 && tuple(run[at - 1]) > place {
                run[at] = run[at - 1];
                at -= 1;
            }
            run[at] = i;
        }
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
