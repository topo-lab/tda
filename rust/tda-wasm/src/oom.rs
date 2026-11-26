//! wasm-only null-allocation telemetry. No allocation, formatting, or JS call
//! is permitted on the failure path. The host reads this record after a trap.
use std::alloc::{GlobalAlloc, Layout, System};

struct Recording;
#[global_allocator]
static ALLOCATOR: Recording = Recording;
// ABI: requested bytes, alignment, function id, phase id (0 = allocator),
// committed wasm pages. JS clears requested bytes at each outer call.
static mut RECORD: [usize; 5] = [0; 5];

#[inline(always)]
pub(crate) fn enter(id: usize, phase: usize) {
    install_capacity_hook();
    // Single-threaded wasm only: no shared-memory/atomics build is supported.
    unsafe {
        core::ptr::write_volatile(core::ptr::addr_of_mut!(RECORD).cast::<usize>().add(2), id);
        memory_phase::set(phase)
    };
}

#[cold]
unsafe fn failed(size: usize, align: usize) {
    let p = core::ptr::addr_of_mut!(RECORD).cast::<usize>();
    unsafe {
        p.write_volatile(size);
        p.add(1).write_volatile(align);
        p.add(3).write_volatile(memory_phase::get());
        p.add(4)
            .write_volatile(core::arch::wasm32::memory_size::<0>());
    }
}

unsafe impl GlobalAlloc for Recording {
    #[inline(always)]
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(layout) };
        if p.is_null() {
            unsafe { failed(layout.size(), layout.align()) };
        }
        p
    }
    #[inline(always)]
    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        let p = unsafe { System.alloc_zeroed(layout) };
        if p.is_null() {
            unsafe { failed(layout.size(), layout.align()) };
        }
        p
    }
    #[inline(always)]
    unsafe fn realloc(&self, p: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        let next = unsafe { System.realloc(p, layout, size) };
        if next.is_null() {
            unsafe { failed(size, layout.align()) };
        }
        next
    }
    #[inline(always)]
    unsafe fn dealloc(&self, p: *mut u8, layout: Layout) {
        unsafe { System.dealloc(p, layout) };
    }
}

#[unsafe(no_mangle)]
pub extern "C" fn __oom_record() -> *const usize {
    core::ptr::addr_of!(RECORD).cast()
}

// Input copies are the one cheap fallible allocation boundary. Use the same
// allocator: a refused reservation returns zero without invoking the OOM handler.
// The generated shim owns successful copies and frees them with System.
#[unsafe(no_mangle)]
pub extern "C" fn oom_reserve(elements: usize, width: usize) -> *mut u8 {
    let Some(size) = elements.checked_mul(width) else {
        return core::ptr::null_mut();
    };
    if size == 0 && width.is_power_of_two() {
        return width as *mut u8;
    }
    let Ok(layout) = Layout::from_size_align(size, width) else {
        return core::ptr::null_mut();
    };
    unsafe { ALLOCATOR.alloc(layout) }
}

/// Layout-refusal record, separate from null-allocation telemetry.
#[unsafe(no_mangle)]
pub extern "C" fn __capacity_record() -> *const core::sync::atomic::AtomicUsize {
    memory_phase::capacity_record()
}

/// A buffer with no wasm32 `Layout` (more than 2,147,483,647 bytes) that a
/// growth path the package does not check asked for: the standard library
/// panics with "capacity overflow" before the allocator sees the request,
/// and the panic traps. The panic hook records it in the capacity record
/// as a refusal of at least 2^31 bytes, alignment 0 (size not known), so
/// the module reports `TOO_LARGE` as for a checked refusal. Any other panic
/// leaves the record empty (an internal trap).
#[inline(always)]
fn install_capacity_hook() {
    static HOOK: std::sync::Once = std::sync::Once::new();
    HOOK.call_once(|| {
        std::panic::set_hook(Box::new(|info| {
            if crate::api::capacity_overflow(info.payload()) {
                record_capacity_overflow();
            }
        }))
    });
}

#[cold]
fn record_capacity_overflow() {
    use core::sync::atomic::Ordering::Relaxed;
    let p = memory_phase::capacity_record();
    // The record's layout: bytes (low, high word), alignment, phase, pages.
    let words: [usize; 5] = [
        1 << 31,
        0,
        0,
        memory_phase::get(),
        core::arch::wasm32::memory_size::<0>(),
    ];
    for (k, w) in words.into_iter().enumerate() {
        // Five words of memory-phase's static capacity record.
        unsafe { (*p.add(k)).store(w, Relaxed) };
    }
}
