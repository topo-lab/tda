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
/// as spread them to two to four each, by the next bits, if these are even. (The
/// values of a lattice with a little noise agree in more bits: long parts.)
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
    let mut pairs = memory_phase::capacity_vec!(longest, longest as u64);
    // (The parts are in order: the short ones between two long ones are sorted
    // as if they were one.)
    let (mut start, mut from) = (0, 0);
    for &end in &next[..parts] {
        let part = start..end as usize;
        start = part.end;
        if part.len() > SHORT {
            let short = from..part.start;
            words.insert(&mut heads[short.clone()], &mut ids[short], &mut pairs);
            words.sort(&mut heads[part.clone()], &mut ids[part], &mut pairs, 0);
            from = start;
        }
    }
    words.insert(&mut heads[from..], &mut ids[from..], &mut pairs);
    ids
}

/// Sorts `ids` by `heads`, which move with them, equal ones as they stand: each
/// from where it stands.
fn by_insertion(heads: &mut [u32], ids: &mut [u32]) {
    for k in 1..ids.len() {
        let (head, id, mut at) = (heads[k], ids[k], k);
        while at > 0 && head < heads[at - 1] {
            (heads[at], ids[at]) = (heads[at - 1], ids[at - 1]);
            at -= 1;
        }
        (heads[at], ids[at]) = (head, id);
    }
}

/// Sorts `ids` by `heads`, which move with them, equal ones as they stand: in a
/// pass for every [`BITS`] of the heads, from the last, unless all agree in them.
#[inline(never)]
fn by_digits(heads: &mut [u32], ids: &mut [u32], pairs: &mut Vec<u64>) {
    let digit = |head: u32, d: usize| (head >> (d as u32 * BITS)) as usize % RADIX;
    let mut counts = [[0u32; RADIX]; 3];
    for &head in &*heads {
        for (d, counts) in counts.iter_mut().enumerate() {
            counts[digit(head, d)] += 1;
        }
    }
    pairs.clear();
    pairs.resize(heads.len(), 0);
    for (d, counts) in counts.iter_mut().enumerate() {
        if counts.contains(&(heads.len() as u32)) {
            continue;
        }
        let mut sum = 0;
        for n in counts.iter_mut() {
            (*n, sum) = (sum, sum + *n);
        }
        for (&head, &id) in heads.iter().zip(&*ids) {
            let next = &mut counts[digit(head, d)];
            pairs[*next as usize] = u64::from(head) << 32 | u64::from(id);
            *next += 1;
        }
        for ((head, id), &pair) in heads.iter_mut().zip(&mut *ids).zip(&*pairs) {
            (*head, *id) = ((pair >> 32) as u32, pair as u32);
        }
    }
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
    /// The key and the words in halves, but for the first.
    fn half(&self, id: u32, k: usize) -> u32 {
        match k {
            0 => (self.key)(id) as u32,
            k => ((self.word)(id, (k - 1) / 2) >> [32, 0][(k - 1) % 2]) as u32,
        }
    }

    fn is_before(&self, a: u32, b: u32) -> bool {
        let words = (0..self.words).map(|k| (self.word)(a, k).cmp(&(self.word)(b, k)));
        let mut order = std::iter::once((self.key)(a).cmp(&(self.key)(b))).chain(words);
        let order = order.find(|order| order.is_ne());
        order.unwrap_or(a.cmp(&b)).is_lt()
    }

    /// Sorts `ids` by `heads`, which move with them, each from where it stands, and
    /// where these are equal by everything else.
    fn insert(&self, heads: &mut [u32], ids: &mut [u32], pairs: &mut Vec<u64>) {
        by_insertion(heads, ids);
        self.sort_equal(heads, ids, pairs, 0);
    }

    /// Sorts `ids` by `heads`, which move with them, and where these are equal
    /// by the halves from `next` on. `pairs` is room to work in.
    fn sort(&self, heads: &mut [u32], ids: &mut [u32], pairs: &mut Vec<u64>, next: usize) {
        if ids.len() <= SHORT {
            by_insertion(heads, ids);
        } else if heads.windows(2).any(|pair| pair[0] > pair[1]) {
            // (Often they do ascend: all are equal.)
            if ids.len() > RADIX {
                by_digits(heads, ids, pairs);
            } else {
                // (Too few for the tables.)
                pairs.clear();
                let both = heads.iter().zip(&*ids);
                pairs.extend(both.map(|(&head, &id)| u64::from(head) << 32 | u64::from(id)));
                pairs.sort_unstable();
                for ((head, id), &pair) in heads.iter_mut().zip(&mut *ids).zip(&*pairs) {
                    (*head, *id) = ((pair >> 32) as u32, pair as u32);
                }
            }
        }
        self.sort_equal(heads, ids, pairs, next);
    }

    /// Sorts the ids with equal heads, which are next to each other, by the halves
    /// from `next` on, each looked up once: symmetric inputs have many values that
    /// are equal or differ only by rounding.
    fn sort_equal(&self, heads: &mut [u32], ids: &mut [u32], pairs: &mut Vec<u64>, next: usize) {
        let mut ids = ids;
        for heads in heads.chunk_by_mut(|a, b| a == b) {
            let (some, rest) = { ids }.split_at_mut(heads.len());
            ids = rest;
            match some {
                [_] => {}
                // (Two are compared but once.)
                [a, b] => {
                    if self.is_before(*b, *a) {
                        std::mem::swap(a, b);
                    }
                }
                // (Only the ids are left, and they often ascend.)
                _ if next > 2 * self.words => some.sort_unstable(),
                _ => {
                    for (head, &id) in heads.iter_mut().zip(&*some) {
                        *head = self.half(id, next);
                    }
                    self.sort(heads, some, pairs, next + 1);
                }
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

    /// Values near three others, with noise in so many of their last bits.
    #[test]
    fn clusters_sort_like_tuples() {
        let mut s = 13u64;
        for bits in 0..=52 {
            let rows: Vec<[u64; 2]> = (0..9000)
                .map(|i| {
                    let noise = (lcg(&mut s) % (1 << bits)) as f64 / (1u64 << 52) as f64;
                    let value = [0.25, 0.5, 0.75][i % 3] * (1.0 + noise);
                    [f64_key(value), lcg(&mut s) % 3]
                })
                .collect();
            let row = |i: u32| &rows[i as usize];
            let mut expect: Vec<u32> = (0..9000).collect();
            expect.sort_by_key(|&i| (row(i), i));
            let source = (0..9000).map(|i| (i, row(i)[0]));
            let got = sorted_by_words(source, 9000, |i| row(i)[0], 1, &|i, _| row(i)[1]);
            assert_eq!(got, expect, "{bits}");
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
