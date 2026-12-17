# order-k Delaunay mosaic fixtures

| file | holds | checked by |
|---|---|---|
| `recorded_builder.tsv` | recorded builds of the order-k Delaunay mosaic builder (1,398 builds) | `../../kfold_recorded_builder.rs` |
| `recorded_extra.tsv` | 25 further recorded builds of 10 clouds (3.1 million simplices) | `../../kfold_native_ports.rs` |
| `rhomboidtiling.txt` | order-k Delaunay mosaics from geoo89/rhomboidtiling (CGAL, exact arithmetic), written by `gen_kfold_fixture.py` with 17 significant digits | `../../kfold_rhomboidtiling.rs` |

These files are recordings: do not edit them. `kfold_exact_recordings.rs`
checks 27 complex/value cases against exact enumeration or exact regularity.
