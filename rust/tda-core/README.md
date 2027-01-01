# topolab-tda

Persistent homology in pure Rust:

- Vietoris–Rips persistence of point clouds and distance matrices, with representatives (cycles or cocycles) and optional edge collapse;
- cubical persistence of 2D images and 3D volumes;
- the weighted alpha complex (3D), the Delaunay–Čech, Čech and witness complexes, and the order-k Delaunay mosaic;
- persistence of any filtered cell complex over Z/p;
- zigzag persistence and vineyards;
- volume-optimal cycles;
- persistence landscapes, persistence images, Betti numbers and Betti curves;
- two-parameter persistence over Z/2 (below);
- persistence modules over commutative ladders: the interval approximation and connected persistence diagram, and the exact decomposition on CL(n), n ≤ 4;
- the bottleneck and Wasserstein distances between persistence diagrams, with an optimal matching (the code of [`topolab-ot`](https://crates.io/crates/topolab-ot)'s).

This is the engine of the npm package [`@topolab/tda`](https://www.npmjs.com/package/@topolab/tda) (0.6.0), compiled natively. Given the same distance matrix, Rips diagrams are bit-identical to GUDHI's. Native and WebAssembly builds give the same bits.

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

## Two-parameter persistence

The module `two_parameter` computes, over Z/2, what RIVET reads off a bifiltration:

- minimal presentations of the homology of function-Rips bifiltrations (`function_rips_presentation_points`, `function_rips_presentation_matrix`), degree-Rips bifiltrations (`degree_rips_presentation_points`, `degree_rips_presentation_matrix`), any bifiltered complex with one grade a cell (`Bifiltration`) or several (`MulticriticalBifiltration`), and FIReps, chain complexes of free bigraded modules (`Firep`, `minimal_presentation`);
- the bigraded Betti numbers and the Hilbert function (`Presentation::betti`, `Presentation::hilbert_function`);
- the fibered barcode, the barcode along a line of non-negative slope (`Presentation::slice`, the line a `Line`);
- the augmented arrangement (`Arrangement`), which answers the barcode along any line from a template stored per cell;
- coarsening onto RIVET's grid of bins (`Presentation::coarsen_bins`);
- RIVET's input files (`parse_rivet_input`, `rivet_presentation`) and its built-in functions on a point cloud or a metric space (`point_function_points`, `point_function_matrix`: ball density, Gaussian density, eccentricity).

```rust
use topolab_tda::two_parameter::{function_rips_presentation_points, Line};

// Four corners of a unit square, and its centre with a larger function value.
let points = [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.5, 0.5];
let values = [0.0, 0.0, 0.0, 0.0, 1.0];
let p = function_rips_presentation_points(&points, 2, &values, f64::INFINITY, 1)?;

// H1: the square's loop is created at (value 0, distance 1), and filled in at
// (1, 1) through the centre and at (0, √2) by the diagonals.
let betti = p.betti();
assert_eq!(betti.b0, vec![[0.0, 1.0]]);
assert_eq!(betti.b1, vec![[1.0, 1.0], [0.0, 2f64.sqrt()]]);

// Up the line at value 0, the loop persists from distance 1 until √2.
let line = Line::from_angle([0.0, 0.0], 90.0)?;
assert_eq!(p.slice(&line), vec![[1.0, 2f64.sqrt()]]);
# Ok::<(), topolab_tda::Error>(())
```

The npm and Python packages call this module: a line given there by its angle or its direction is built by `Line::from_angle` or `Line::new`, and a RIVET file is read by `parse_rivet_input`, so the three give the same bits.

Each persistence function of the npm package has one function here with the same options: `rips::rips_from_points`, `persistence::complex_persistence`, `cubical::cubical_persistence` (any number of axes), `geometry::cech::cech_persistence`, `alpha::alpha_persistence`, `kfold::order_k_delaunay_mosaic_persistence`, `ellipsoid::rips_persistence`, `ellipsoid::cech::persistence`, `wing::persistence` and `boxes::box_filtration_persistence`. The npm and Python packages call the same function or the same steps (a builder, then `Complex::persistence`), so the three give the same bits.

```rust
use topolab_tda::cubical::{cubical_persistence, Construction};

// A 3 x 3 image whose centre is higher than its ring: a loop is created at 0
// and destroyed at 5, when the centre fills it.
let image = [0.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 0.0];
let pairs = cubical_persistence(&[3, 3], &image, Construction::T, 2)?;
assert!(pairs.iter().any(|p| p.dim == 1 && p.birth == 0.0 && p.death == 5.0));
# Ok::<(), topolab_tda::Error>(())
```

Documentation:

- [API reference](https://docs.rs/topolab-tda) on docs.rs;
- [Getting started](https://topolab.ai/tda/docs/getting-started/?lang=rust), in Rust: a first computation and the errors;
- [the API reference](https://topolab.ai/tda/docs/api/?lang=rust), in Rust: the Rust items behind each npm function;
- [the guides](https://topolab.ai/tda/docs/guides/alpha-complex/): what each computation is, its options and its limits;
- [topolab TDA](https://topolab.ai/tda/).

## Licence

MIT AND BSL-1.0: MIT (LICENSE), and BSL-1.0 for the parts of the network simplex of `distances` translated from LEMON. THIRD_PARTY_LICENSES.md lists the files ported from, or following, GUDHI, Geogram, LEMON, musl and LLVM compiler-rt, with their notices.
