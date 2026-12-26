//! Stable sorts by 64-bit keys, with a payload or by several words.

/// Order-preserving map from a non-NaN `f64` to `u64` for the IEEE total
/// order: `-0.0` below `+0.0`, otherwise `a < b` as floats iff
/// `key(a) < key(b)`.
#[inline]
pub(crate) fn f64_total_key(v: f64) -> u64 {
    let b = v.to_bits();
    if b >> 63 == 1 {
        !b
    } else {
        b | (1 << 63)
    }
}

/// Order-preserving map from a non-NaN `f64` to `u64`: `a < b` as floats iff
/// `key(a) < key(b)`. `-0.0` and `+0.0` map to the same key.
#[inline]
pub(crate) fn f64_key(v: f64) -> u64 {
    let v = if v == 0.0 { 0.0 } else { v };
    let b = v.to_bits();
    if b >> 63 == 1 {
        !b
    } else {
        b | (1 << 63)
    }
}

const BITS: u32 = 11;
const RADIX: usize = 1 << BITS;
const MASK: u64 = (RADIX as u64) - 1;

/// Sorts `keys` ascending and permutes `vals` alongside. Stable: equal keys
/// keep their input order. Digits on which all keys agree are skipped.
pub(crate) fn radix_sort<T: Copy + Default>(keys: &mut Vec<u64>, vals: &mut Vec<T>) {
    let n = keys.len();
    debug_assert_eq!(n, vals.len());
    if n < 2 {
        return;
    }
    if n <= 48 {
        for i in 1..n {
            let (k, v) = (keys[i], vals[i]);
            let mut j = i;
            while j > 0 && keys[j - 1] > k {
                keys[j] = keys[j - 1];
                vals[j] = vals[j - 1];
                j -= 1;
            }
            keys[j] = k;
            vals[j] = v;
        }
        return;
    }
    let first = keys[0];
    let mut varying = 0u64;
    for &k in keys.iter() {
        varying |= k ^ first;
    }
    if varying == 0 {
        return;
    }
    let mut shifts = [0u32; 6];
    let mut passes = 0;
    for p in 0..6 {
        let s = p * BITS;
        if (varying >> s) & MASK != 0 {
            shifts[passes] = s;
            passes += 1;
        }
    }
    let shifts = &shifts[..passes];
    let mut hist =
        memory_phase::capacity_repeat!(0u32, passes * RADIX, (passes) as u64 * (RADIX) as u64);
    for &k in keys.iter() {
        for (i, &s) in shifts.iter().enumerate() {
            hist[i * RADIX + ((k >> s) & MASK) as usize] += 1;
        }
    }
    let mut tk = memory_phase::capacity_repeat!(0u64, n, (n) as u64);
    let mut tv = memory_phase::capacity_repeat!(T::default(), n, (n) as u64);
    for (i, &s) in shifts.iter().enumerate() {
        let h = &mut hist[i * RADIX..(i + 1) * RADIX];
        let mut sum = 0u32;
        for c in h.iter_mut() {
            let t = *c;
            *c = sum;
            sum += t;
        }
        for (&k, &v) in keys.iter().zip(vals.iter()) {
            let b = ((k >> s) & MASK) as usize;
            let pos = h[b] as usize;
            h[b] += 1;
            tk[pos] = k;
            tv[pos] = v;
        }
        core::mem::swap(keys, &mut tk);
        core::mem::swap(vals, &mut tv);
    }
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

/// Stable sort of `ids` by `key`, and where it is equal by `words` more words,
/// the first first.
pub(crate) fn sort_by_words(
    ids: &mut Vec<u32>,
    key: impl Fn(u32) -> u64,
    words: usize,
    word: &dyn Fn(u32, usize) -> u64,
) {
    let mut keys: Vec<u64> = memory_phase::capacity_collect!(ids.iter().map(|&x| key(x)));
    radix_sort_by_key(&mut keys, ids);
    let mut rest = &mut ids[..];
    for run in keys.chunk_by(|a, b| a == b) {
        let (tied, after) = rest.split_at_mut(run.len());
        rest = after;
        if tied.len() > 1 {
            sort_tied(tied, words, word);
        }
    }
}

/// Stable sort of `ids` by `words` words, the first first: one sort for each,
/// from the last, as each keeps the order of the one before among equals.
pub(crate) fn sort_tied(ids: &mut [u32], words: usize, word: &dyn Fn(u32, usize) -> u64) {
    let mut sorted: Vec<u32> = memory_phase::capacity_collect!(ids.iter().copied());
    for k in (0..words).rev() {
        let mut keys = memory_phase::capacity_collect!(sorted.iter().map(|&x| word(x, k)));
        radix_sort_by_key(&mut keys, &mut sorted);
    }
    ids.copy_from_slice(&sorted);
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

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state >> 11
    }

    #[test]
    fn sorts_stably() {
        let mut s = 7u64;
        for &n in &[0usize, 1, 2, 47, 48, 49, 1000, 5000] {
            for spread in [3u64, 1 << 20, u64::MAX] {
                let mut keys: Vec<u64> = (0..n).map(|_| lcg(&mut s) % spread.max(1)).collect();
                let mut vals: Vec<u32> = (0..n as u32).collect();
                let mut expect: Vec<(u64, u32)> =
                    keys.iter().copied().zip(vals.iter().copied()).collect();
                expect.sort_by_key(|&(k, v)| (k, v));
                radix_sort(&mut keys, &mut vals);
                let got: Vec<(u64, u32)> = keys.into_iter().zip(vals).collect();
                assert_eq!(got, expect, "n={n} spread={spread}");
            }
        }
    }

    #[test]
    fn words_sort_like_tuples() {
        let mut s = 11u64;
        for n in [0usize, 1, 2, 3, 40, 500, 6000] {
            for spread in [1, 3, 40, u64::MAX] {
                let rows: Vec<[u64; 3]> = (0..n)
                    .map(|_| std::array::from_fn(|_| lcg(&mut s) % spread))
                    .collect();
                // (Not in order, so that keeping it can be seen.)
                let start: Vec<u32> = (0..n as u32).rev().collect();
                for words in 0..3 {
                    let mut expect = start.clone();
                    expect.sort_by_key(|&i| rows[i as usize][..=words].to_vec());
                    let mut got = start.clone();
                    let word = |i: u32, k: usize| rows[i as usize][k];
                    sort_by_words(&mut got, |i| word(i, 0), words, &|i, k| word(i, k + 1));
                    assert_eq!(got, expect, "n={n} spread={spread} words={words}");
                }
            }
        }
    }

    #[test]
    fn float_keys_are_monotone() {
        let xs = [
            f64::NEG_INFINITY,
            -1e300,
            -1.5,
            -1e-300,
            -0.0,
            0.0,
            1e-300,
            0.5,
            1.0,
            1e300,
            f64::INFINITY,
        ];
        for w in xs.windows(2) {
            let [a, b] = [w[0], w[1]];
            assert!(a <= b);
            assert_eq!(
                f64_key(a).cmp(&f64_key(b)),
                a.partial_cmp(&b).unwrap(),
                "{a} {b}"
            );
        }
    }
}
