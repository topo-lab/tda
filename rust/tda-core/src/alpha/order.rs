//! The filtration order of a bulk filtration: by value (`-0` equal to `+0`), then
//! by dimension, then lexicographically on the increasing vertex lists. That
//! is a total order, so the result does not depend on how ties arrive.

use super::{Filtration, FiltrationOrder};
use crate::Error;

/// Monotone map from doubles to unsigned keys, with `-0` and `+0` equal.
/// NaN has no place in it; callers refuse NaN first.
#[inline]
pub(crate) fn order_key(v: f64) -> u64 {
    crate::sort::f64_key(v)
}

/// Stable sort of `(keys, ids)` by key: insertion sort up to 64 keys, a
/// comparison sort of `(key, position)` up to 4,096, else an LSD radix sort, 8 bits per pass
/// below 2^16 keys and 16 bits above, on the digits that vary (one counting
/// pass for all of them). Every branch is a stable sort by key, so they all
/// give the same permutation.
pub(crate) fn radix_sort_by_key(keys: &mut Vec<u64>, ids: &mut Vec<u32>) {
    let n = keys.len();
    if n < 2 {
        return;
    }
    if n <= 64 {
        for i in 1..n {
            let (k, id) = (keys[i], ids[i]);
            let mut j = i;
            while j > 0 && keys[j - 1] > k {
                keys[j] = keys[j - 1];
                ids[j] = ids[j - 1];
                j -= 1;
            }
            keys[j] = k;
            ids[j] = id;
        }
        return;
    }
    if n <= 4096 {
        // (key, position) is a total order: sorting by it is the stable
        // sort by key. Packed into one u128 it sorts with one comparison.
        let mut rows: Vec<u128> = memory_phase::capacity_collect!(keys
            .iter()
            .enumerate()
            .map(|(i, &k)| (u128::from(k) << 32) | i as u128));
        rows.sort_unstable();
        let ids2: Vec<u32> =
            memory_phase::capacity_collect!(rows.iter().map(|&r| ids[r as u32 as usize]));
        for (k, &r) in keys.iter_mut().zip(&rows) {
            *k = (r >> 32) as u64;
        }
        *ids = ids2;
        return;
    }
    let first = keys[0];
    let varying = keys.iter().fold(0u64, |acc, &k| acc | (k ^ first));
    if varying == 0 {
        return;
    }
    if n < (1 << 16) {
        lsd::<256>(keys, ids, varying);
    } else {
        lsd::<65536>(keys, ids, varying);
    }
}

/// The LSD passes of [`radix_sort_by_key`] with `R` buckets per digit (a
/// power of two): one counting pass for every digit that varies, then one
/// stable scatter per digit. `R` is a constant so that the bucket index,
/// masked to `R - 1`, needs no bounds check.
fn lsd<const R: usize>(keys: &mut Vec<u64>, ids: &mut Vec<u32>, varying: u64) {
    let n = keys.len();
    let bits = R.trailing_zeros();
    let mask = (R - 1) as u64;
    let mut shifts = [0u32; 8];
    let mut passes = 0;
    let mut s = 0;
    while s < 64 {
        if (varying >> s) & mask != 0 {
            shifts[passes] = s;
            passes += 1;
        }
        s += bits;
    }
    let shifts = &shifts[..passes];
    let mut count = memory_phase::capacity_repeat!(0u32, passes * R, (passes) as u64 * (R) as u64);
    {
        let mut tables: Vec<&mut [u32; R]> = memory_phase::capacity_collect!(count
            .chunks_exact_mut(R)
            .map(|c| c.try_into().expect("a chunk of R counters")));
        for &k in keys.iter() {
            for (c, &s) in tables.iter_mut().zip(shifts) {
                c[((k >> s) & mask) as usize] += 1;
            }
        }
    }
    let mut keys2 = memory_phase::capacity_repeat!(0u64, n, (n) as u64);
    let mut ids2 = memory_phase::capacity_repeat!(0u32, n, (n) as u64);
    for (c, &s) in count.chunks_exact_mut(R).zip(shifts) {
        let c: &mut [u32; R] = c.try_into().expect("a chunk of R counters");
        let mut sum = 0u32;
        for b in c.iter_mut() {
            let t = *b;
            *b = sum;
            sum += t;
        }
        {
            let (k2, i2) = (&mut keys2[..n], &mut ids2[..n]);
            for (&k, &id) in keys.iter().zip(ids.iter()) {
                let slot = &mut c[((k >> s) & mask) as usize];
                let at = *slot as usize;
                *slot += 1;
                k2[at] = k;
                i2[at] = id;
            }
        }
        core::mem::swap(keys, &mut keys2);
        core::mem::swap(ids, &mut ids2);
    }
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
                ids[a..b].sort_unstable_by(|&x, &y| documented(x, y));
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
