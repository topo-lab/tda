//! Flat sorted key tables and sorted-set helpers.
//!
//! A table holds fixed-width records of point indices (`stride` each),
//! sorted lexicographically and distinct, searched by bisection. A rhomboid
//! `(A_in, A_on)` with `|A_on| = m` is the record of `k` slots holding `A_in`
//! ascending, padded with -1, followed by the m entries of `A_on`
//! ascending; indices are non-negative, so equal records are equal
//! rhomboids.

/// Sorts the records of `data` and removes repeats.
pub(super) fn sort_unique(data: &mut Vec<i32>, stride: usize) {
    if stride == 0 || data.is_empty() {
        return;
    }
    let count = data.len() / stride;
    let mut order: Vec<usize> = (0..count).collect();
    {
        let rec = |i: usize| &data[i * stride..(i + 1) * stride];
        order.sort_unstable_by(|&a, &b| rec(a).cmp(rec(b)));
    }
    let mut out: Vec<i32> = Vec::with_capacity(data.len());
    for &i in &order {
        let r = &data[i * stride..(i + 1) * stride];
        if !out.is_empty() && &out[out.len() - stride..] == r {
            continue;
        }
        out.extend_from_slice(r);
    }
    *data = out;
}

/// The position of `key` in a sorted, distinct table, or `None`.
pub(super) fn find(data: &[i32], stride: usize, key: &[i32]) -> Option<usize> {
    if stride == 0 || data.is_empty() {
        return None;
    }
    let (mut lo, mut hi) = (0usize, data.len() / stride);
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if data[mid * stride..(mid + 1) * stride] < *key {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    (lo < data.len() / stride && data[lo * stride..(lo + 1) * stride] == *key).then_some(lo)
}

/// Inserts `x` into the ascending `v` after any equal entry
/// (`std::upper_bound`).
#[inline]
pub(super) fn insert_sorted(v: &mut Vec<i32>, x: i32) {
    let at = v.partition_point(|&y| y <= x);
    v.insert(at, x);
}

/// The intersection of two ascending lists.
pub(super) fn intersect(a: &[i32], b: &[i32]) -> Vec<i32> {
    let mut out = Vec::with_capacity(a.len().min(b.len()));
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if a[i] < b[j] {
            i += 1;
        } else if b[j] < a[i] {
            j += 1;
        } else {
            out.push(a[i]);
            i += 1;
            j += 1;
        }
    }
    out
}

/// The union of two ascending lists of distinct entries.
pub(super) fn union(a: &[i32], b: &[i32]) -> Vec<i32> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        if a[i] < b[j] {
            out.push(a[i]);
            i += 1;
        } else if b[j] < a[i] {
            out.push(b[j]);
            j += 1;
        } else {
            out.push(a[i]);
            i += 1;
            j += 1;
        }
    }
    out.extend_from_slice(&a[i..]);
    out.extend_from_slice(&b[j..]);
    out
}

/// `a` minus `b`, both ascending.
pub(super) fn difference(a: &[i32], b: &[i32]) -> Vec<i32> {
    let mut out = Vec::with_capacity(a.len());
    let mut j = 0;
    for &x in a {
        while j < b.len() && b[j] < x {
            j += 1;
        }
        if j < b.len() && b[j] == x {
            j += 1;
            continue;
        }
        out.push(x);
    }
    out
}
