//! High-water requested bytes while constructing the complete native CSR.
//! Keep this test in its own process so no other test allocates concurrently.
use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use topolab_tda::chromatic_alpha::chromatic_alpha_complex;

struct Counter;
#[global_allocator]
static COUNTER: Counter = Counter;
static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);

unsafe impl GlobalAlloc for Counter {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let p = unsafe { System.alloc(layout) };
        if !p.is_null() {
            let live = LIVE.fetch_add(layout.size(), Relaxed) + layout.size();
            PEAK.fetch_max(live, Relaxed);
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, layout: Layout) {
        LIVE.fetch_sub(layout.size(), Relaxed);
        unsafe { System.dealloc(p, layout) };
    }
    unsafe fn realloc(&self, p: *mut u8, layout: Layout, size: usize) -> *mut u8 {
        let q = unsafe { System.realloc(p, layout, size) };
        if !q.is_null() {
            LIVE.fetch_sub(layout.size(), Relaxed);
            let live = LIVE.fetch_add(size, Relaxed) + size;
            PEAK.fetch_max(live, Relaxed);
        }
        q
    }
}

#[test]
fn spatial_three_colour_peak_is_bounded_by_csr_size() {
    let mut seed = 237u64;
    let points: Vec<_> = (0..3000)
        .map(|_| {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        })
        .collect();
    let labels: Vec<_> = (0..1000).map(|i| i % 3).collect();
    let start = LIVE.load(Relaxed);
    PEAK.store(start, Relaxed);
    let k = chromatic_alpha_complex(&points, 3, &labels, f64::INFINITY, None).unwrap();
    let peak = PEAK.load(Relaxed) - start;
    let floor = 4 * k.vertices.len() + 4 * k.offsets.len() + 8 * k.values.len();
    assert_eq!(k.values.len(), 317631);
    assert!(peak <= 5 * floor / 2, "peak {peak}, CSR bytes {floor}");
}
