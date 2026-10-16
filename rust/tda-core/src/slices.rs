//! Slice equality without `memcmp`.
//!
//! `a == b` on slices of integers compiles to a call of `memcmp` (or
//! `bcmp`). On `wasm32-unknown-unknown` that is compiler_builtins' byte
//! loop, slower than the `memcmp` of the Emscripten module (Emscripten's,
//! four bytes at a time) in the k-fold cover's key lookups
//! (`research/rust-port-2026-10/21-bindgen-compute-gap.md`). [`same`]
//! compares element by element: the same answer, one load per element.

/// `a == b`, element by element (no `memcmp`).
#[inline]
pub(crate) fn same<T: Copy + PartialEq>(a: &[T], b: &[T]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x == y)
}

#[cfg(test)]
mod tests {
    use super::same;

    #[test]
    fn same_is_slice_equality() {
        let rows: [&[i32]; 7] = [
            &[],
            &[0],
            &[1],
            &[0, 1],
            &[1, 0],
            &[0, 1, 2, 3, 4],
            &[0, 1, 2, 3, 5],
        ];
        for a in rows {
            for b in rows {
                assert_eq!(same(a, b), a == b, "{a:?} {b:?}");
            }
        }
        assert!(same(&[u32::MAX, 7], &[u32::MAX, 7]));
        assert!(!same(&[-1i32], &[1]));
        // Every position of a long row is compared.
        let x: Vec<i32> = (0..100).collect();
        for i in 0..100 {
            let mut y = x.clone();
            y[i] += 1;
            assert!(!same(&x, &y), "{i}");
        }
        assert!(same(&x, &x.clone()));
    }
}
