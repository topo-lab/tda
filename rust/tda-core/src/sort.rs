//! Sorts by 64-bit keys: a stable one with a payload, and one of ids by several
//! words.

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

/// Sorts distinct `ids` by `key`, where it is equal by `words` more words, the
/// first first, and then by themselves.
pub(crate) fn sort_by_words(
    ids: &mut [u32],
    key: impl Fn(u32) -> u64,
    words: usize,
    word: &dyn Fn(u32, usize) -> u64,
) {
    let mut heads: Vec<u32> =
        memory_phase::capacity_collect!(ids.iter().map(|&x| (key(x) >> 32) as u32));
    let (key, count) = (&key, ids.len());
    let mut pairs = memory_phase::capacity_vec!(count, count as u64);
    Words { key, words, word }.sort(&mut heads, ids, &mut pairs, 0);
}

/// The `count` ids that `source` gives with their keys, in the order of
/// [`sort_by_words`]. Each is written into its part, by the leading bits of its
/// key, and then it has only a few places to move.
///
/// The keys are those of doubles. Their sign and exponent say little: values of
/// one kind have a few exponents, and a zero or one huge value adds a thousand
/// that nothing has. So the keys with the same first 12 bits share as many parts
/// as spread them to two to four each, by the next bits, if these are even.
pub(crate) fn sorted_by_words(
    source: impl Iterator<Item = (u32, u64)> + Clone,
    count: usize,
    key: impl Fn(u32) -> u64,
    words: usize,
    word: &dyn Fn(u32, usize) -> u64,
) -> Vec<u32> {
    const LEADS: usize = 1 << 12;
    let mut ids = memory_phase::capacity_repeat!(0, count, count as u64);
    if count < LEADS / 4 {
        // (Too few for the tables.)
        for (at, (id, _)) in ids.iter_mut().zip(source) {
            *at = id;
        }
        sort_by_words(&mut ids, key, words, word);
        return ids;
    }
    // Of each lead its keys, and then its first part and how many bits choose
    // among its parts.
    let mut leads = memory_phase::capacity_repeat!([0u32; 2], LEADS, LEADS as u64);
    let lead = |key: u64| (key >> 52) as usize;
    source.clone().for_each(|(_, key)| leads[lead(key)][0] += 1);
    let mut parts = 0;
    for [first, bits] in leads.iter_mut().filter(|lead| lead[0] > 0) {
        *bits = first.ilog2().saturating_sub(1);
        *first = parts;
        parts += 1 << *bits;
    }
    let part = |key: u64| {
        let [first, bits] = leads[lead(key)];
        first as usize + ((key & ((1 << 52) - 1)) >> (52 - bits)) as usize
    };
    let parts = parts as usize;
    let mut next = memory_phase::capacity_repeat!(0u32, parts + 1, parts as u64 + 1);
    source.clone().for_each(|(_, key)| next[part(key) + 1] += 1);
    let longest = next.iter().fold(0, |most, &count| count.max(most)) as usize;
    for p in 1..=parts {
        next[p] += next[p - 1];
    }
    let mut heads = memory_phase::capacity_repeat!(0, count, count as u64);
    source.for_each(|(id, key)| {
        let next = &mut next[part(key)];
        (ids[*next as usize], heads[*next as usize]) = (id, (key >> 32) as u32);
        *next += 1;
    });
    let key = &key;
    let words = Words { key, words, word };
    let room = longest.min(count / 8);
    let mut pairs = memory_phase::capacity_vec!(room, room as u64);
    // (The parts are in order: the short ones between two long ones are sorted
    // as if they were one.)
    let (mut start, mut from) = (0, 0);
    for &end in &next[..parts] {
        let part = start..end as usize;
        start = part.end;
        if part.len() > SHORT {
            let short = from..part.start;
            words.insert(&mut heads[short.clone()], &mut ids[short]);
            words.sort(&mut heads[part.clone()], &mut ids[part], &mut pairs, 0);
            from = start;
        }
    }
    words.insert(&mut heads[from..], &mut ids[from..]);
    ids
}

/// So many ids are sorted by insertion.
const SHORT: usize = 16;

/// What ids are sorted by.
struct Words<'a> {
    key: &'a dyn Fn(u32) -> u64,
    words: usize,
    word: &'a dyn Fn(u32, usize) -> u64,
}

impl Words<'_> {
    /// The words in halves, but for the first, and at last the id.
    fn half(&self, id: u32, k: usize) -> u32 {
        match k {
            0 => (self.key)(id) as u32,
            k if k <= 2 * self.words => {
                ((self.word)(id, (k - 1) / 2) >> [32, 0][(k - 1) % 2]) as u32
            }
            _ => id,
        }
    }

    fn is_before(&self, a: u32, b: u32) -> bool {
        let words = (0..self.words).map(|k| (self.word)(a, k).cmp(&(self.word)(b, k)));
        let mut order = std::iter::once((self.key)(a).cmp(&(self.key)(b))).chain(words);
        let order = order.find(|order| order.is_ne());
        order.unwrap_or(a.cmp(&b)).is_lt()
    }

    /// Sorts `ids` by `heads`, which move with them, and where these are equal by
    /// everything else, each from where it stands.
    fn insert(&self, heads: &mut [u32], ids: &mut [u32]) {
        for k in 1..ids.len() {
            let (head, id, mut at) = (heads[k], ids[k], k);
            while at > 0
                && head <= heads[at - 1]
                && (head < heads[at - 1] || self.is_before(id, ids[at - 1]))
            {
                (heads[at], ids[at]) = (heads[at - 1], ids[at - 1]);
                at -= 1;
            }
            (heads[at], ids[at]) = (head, id);
        }
    }

    /// Sorts `ids` by `heads`, which move with them, and where these are equal
    /// by the halves from `next` on. `pairs` is room to work in.
    fn sort(&self, heads: &mut [u32], ids: &mut [u32], pairs: &mut Vec<u64>, next: usize) {
        let n = ids.len();
        if n <= SHORT {
            return self.insert(heads, ids);
        }
        // (Often they ascend: equal ones, and at last the ids.)
        if heads.windows(2).any(|pair| pair[0] > pair[1]) {
            if n > pairs.capacity() {
                // In place into two parts, by the first bit that differs.
                let bits = heads.iter().fold(0, |bits, &head| bits | (head ^ heads[0]));
                let (mut low, mut high) = (0, n);
                while low < high {
                    if heads[low] >> bits.ilog2() & 1 == 0 {
                        low += 1;
                    } else {
                        high -= 1;
                        heads.swap(low, high);
                        ids.swap(low, high);
                    }
                }
                self.sort(&mut heads[..low], &mut ids[..low], pairs, next);
                return self.sort(&mut heads[low..], &mut ids[low..], pairs, next);
            }
            pairs.clear();
            let both = heads.iter().zip(&*ids);
            pairs.extend(both.map(|(&head, &id)| u64::from(head) << 32 | u64::from(id)));
            pairs.sort_unstable();
            for ((head, id), &pair) in heads.iter_mut().zip(&mut *ids).zip(&*pairs) {
                (*head, *id) = ((pair >> 32) as u32, pair as u32);
            }
        }
        let mut start = 0;
        for end in 1..=n {
            if end < n && heads[end] == heads[start] {
                continue;
            }
            let run = start..end;
            start = end;
            if run.len() > 1 {
                let (heads, ids) = (&mut heads[run.clone()], &mut ids[run]);
                if ids.len() > SHORT {
                    for (head, &id) in heads.iter_mut().zip(&*ids) {
                        *head = self.half(id, next);
                    }
                }
                self.sort(heads, ids, pairs, next + 1);
            }
        }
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
        // Like the values of a filtration: zeros, a few exponents, repeated
        // values, some negative ones and some a thousand exponents away.
        let mut value = |kind: u64| {
            let x = (1 + lcg(&mut s) % (1 << kind)) as f64;
            f64_key(match lcg(&mut s) % 16 {
                0..=3 => 0.0,
                4 => -x,
                5 => x * 1e300,
                6 => x * 1e-300,
                _ => x,
            })
        };
        let doubles: Vec<Vec<[u64; 3]>> = [2, 12, 50]
            .map(|kind| (0..9000).map(|_| [0; 3].map(|_| value(kind))).collect())
            .into();
        for n in [0usize, 1, 2, 3, 40, 500, 1194, 6000, 9000] {
            for spread in [1, 3, 40, u64::MAX, 0, 0, 0].into_iter().enumerate() {
                let rows: Vec<[u64; 3]> = match spread {
                    (kind, 0) => doubles[kind - 4][..n].to_vec(),
                    (_, spread) => (0..n)
                        .map(|_| std::array::from_fn(|_| lcg(&mut s) % spread))
                        .collect(),
                };
                let start: Vec<u32> = (0..n as u32).rev().collect();
                for words in 0..3 {
                    let mut expect = start.clone();
                    expect.sort_by_key(|&i| (rows[i as usize][..=words].to_vec(), i));
                    let mut got = start.clone();
                    let word = |i: u32, k: usize| rows[i as usize][k];
                    sort_by_words(&mut got, |i| word(i, 0), words, &|i, k| word(i, k + 1));
                    assert_eq!(got, expect, "n={n} spread={spread:?} words={words}");
                    // (All but some, given with their keys.)
                    let source = (0..n as u32).filter(|i| i % 7 != 3);
                    let given = source.map(|i| (i, word(i, 0)));
                    expect.retain(|i| i % 7 != 3);
                    let (count, key) = (expect.len(), |i| word(i, 0));
                    let next = |i: u32, k: usize| word(i, k + 1);
                    let got = sorted_by_words(given, count, key, words, &next);
                    assert_eq!(got, expect, "n={n} spread={spread:?} words={words}");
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
