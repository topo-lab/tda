# topolab-tda

Persistent homology in pure Rust:

- Vietoris–Rips persistence of point clouds and distance matrices, with representatives (cycles or cocycles) and optional edge collapse;
- cubical persistence of 2D images and 3D volumes;
- the weighted alpha complex (3D), the Delaunay–Čech, Čech and witness complexes, and the k-fold cover complex;
- persistence of any filtered cell complex over Z/p;
- zigzag persistence and vineyards;
- volume-optimal cycles;
- persistence landscapes, persistence images, Betti numbers and Betti curves.

This is the engine of the npm package [`@topolab/tda`](https://www.npmjs.com/package/@topolab/tda) (0.3.0), compiled natively. Given the same distance matrix, Rips diagrams are bit-identical to GUDHI's. Native and WebAssembly builds give the same bits. The bottleneck and Wasserstein distances between diagrams are in [`topolab-ot`](https://crates.io/crates/topolab-ot).

```rust
use topolab_tda::rips::{rips_from_points, RipsOptions};

// Twelve points on the unit circle, row-major (x, y).
let points: Vec<f64> = (0..12)
    .flat_map(|k| {
        let t = k as f64 * std::f64::consts::TAU / 12.0;
        [t.cos(), t.sin()]
    })
    .collect();

let pairs = rips_from_points(&points, 2, &RipsOptions::default())?;

// One connected component persists forever, and one loop is created and destroyed.
assert_eq!(pairs.iter().filter(|p| p.dim == 0 && p.death.is_infinite()).count(), 1);
assert_eq!(pairs.iter().filter(|p| p.dim == 1).count(), 1);
# Ok::<(), topolab_tda::Error>(())
```

A diagram is a list of `Pair { dim, birth, death }` with `death > birth`. Classes that persist forever have `death = f64::INFINITY`. Invalid input returns an `Error`; the engines do not panic on it.

Documentation: <https://docs.rs/topolab-tda> and <https://topolab.ai/tda/>.

## Licence

MIT (LICENSE). THIRD_PARTY_LICENSES.md lists the files ported from, or following, GUDHI, Geogram, musl and LLVM compiler-rt, with their notices.
