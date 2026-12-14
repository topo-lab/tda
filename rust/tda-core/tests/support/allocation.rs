//! Real try_reserve failures on small complexes. This allocator is local to
//! this integration test executable. Refuse one specific layout on the calling
//! thread, then forward even the allocation of the diagnostic to System.
use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
thread_local! {
    pub(super) static REQUEST: Cell<(usize,usize,usize)> = const { Cell::new((0,0,0)) };
}

#[global_allocator]
static ALLOCATOR: Refuse = Refuse;
struct Refuse;

// SAFETY: a null result is permitted for an allocation failure. All non-null
// blocks come from System, with the caller's layout. No allocation, panic or
// destructor in the thread-local check. Deallocation is never intercepted.
unsafe impl GlobalAlloc for Refuse {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let deny = REQUEST
            .try_with(|request| {
                let (size, align, n) = request.get();
                if n > 0 && (layout.size(), layout.align()) == (size, align) {
                    request.set((size, align, n - 1));
                    return n == 1;
                }
                false
            })
            .unwrap_or(false);
        if deny {
            std::ptr::null_mut()
        } else {
            // SAFETY: unchanged layout.
            unsafe { System.alloc(layout) }
        }
    }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        // SAFETY: forward resizes, including shrink_to_fit, unchanged.
        unsafe { System.realloc(ptr, layout, new_size) }
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: all successful allocations used System.
        unsafe { System.dealloc(ptr, layout) }
    }
}
