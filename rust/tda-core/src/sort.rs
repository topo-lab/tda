//! Stable LSD radix sort on 64-bit keys with a payload.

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
pub(crate) fn try_radix_sort<T: Copy + Default>(
    keys: &mut Vec<u64>,
    vals: &mut Vec<T>,
) -> Result<(), crate::Error> {
    let n = keys.len();
    debug_assert_eq!(n, vals.len());
    if n < 2 {
        return Ok(());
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
        return Ok(());
    }
    let first = keys[0];
    let mut varying = 0u64;
    for &k in keys.iter() {
        varying |= k ^ first;
    }
    if varying == 0 {
        return Ok(());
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
    let mut hist = crate::memory::filled(passes * RADIX, 0u32)?;
    for &k in keys.iter() {
        for (i, &s) in shifts.iter().enumerate() {
            hist[i * RADIX + ((k >> s) & MASK) as usize] += 1;
        }
    }
    let mut tk = crate::memory::filled(n, 0u64)?;
    let mut tv = crate::memory::filled(n, T::default())?;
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
    Ok(())
}

#[cfg(test)]
pub(crate) fn radix_sort<T: Copy + Default>(keys: &mut Vec<u64>, vals: &mut Vec<T>) {
    try_radix_sort(keys, vals).unwrap();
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
            if w[0] == w[1] {
                assert_eq!(f64_key(w[0]), f64_key(w[1]));
            } else {
                assert!(f64_key(w[0]) < f64_key(w[1]), "{} {}", w[0], w[1]);
            }
        }
    }
}
