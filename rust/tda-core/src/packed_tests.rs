//! Simulate a preceding chunk of a packed output. Only the size passed
//! to an offset check changes. The guard, its limit, and all handling of
//! success and failure are the same as for a contiguous buffer.
use std::cell::Cell;

thread_local! {
    static PREFIX: Cell<(&'static str,usize)> = const { Cell::new(("",0)) };
}

pub(crate) fn count(table: &str, len: usize) -> usize {
    let (name, earlier) = PREFIX.get();
    if name == table {
        earlier.saturating_add(len)
    } else {
        len
    }
}

pub(crate) fn with_prefix<T>(table: &'static str, length: usize, run: impl FnOnce() -> T) -> T {
    struct Reset((&'static str, usize));
    impl Drop for Reset {
        fn drop(&mut self) {
            PREFIX.set(self.0);
        }
    }
    let _reset = Reset(PREFIX.replace((table, length)));
    run()
}
