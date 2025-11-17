# GUDHI-WASM Complete Porting Roadmap

*Based on inspection of GUDHI v3.11.0 installed at /usr/include/gudhi*

## GUDHI Modules Inventory

Total modules inspected: **50+ header files**
Major categories: **10 functional areas**

---

## 1. Simplicial Complex Construction (Core)

### Alpha_complex.h ✅ DONE
**Lines**: 541 | **Priority**: 🔴 P0 | **Status**: ✅ Implemented

```cpp
class Alpha_complex<Kernel>
  ✅ create_complex(Simplex_tree&, max_alpha_square)
  ⏳ get_point(vertex_handle)
```

**Current**: 3D weighted points
**TODO**: 2D, arbitrary dimension, periodic boundaries

---

### Alpha_complex_3d.h ⏳ PLANNED
**Lines**: 596 | **Priority**: 🟡 P1 | **Status**: ⏳ Planned

```cpp
class Alpha_complex_3d<Complexity, WeightedAlpha, Periodic>
  ⏳ Optimized 3D version
  ⏳ Exact predicates (requires CGAL exact kernel)
  ⏳ Periodic version
```

**Effort**: 2-3 weeks
**Blocker**: May need GMP/MPFR for exact kernel

---

### Rips_complex.h ❌ BLOCKED
**Lines**: ~300 | **Priority**: 🔴 P0 | **Status**: ❌ Blocked

```cpp
class Rips_complex<Filtration_value>
  ❌ create_complex(Simplex_tree&, dim_max) // Point cloud - BLOCKED
  ⏳ Distance matrix version - Alternative approach
```

**Blocking Issue**: `Simplex_tree::insert_graph()` uses Boost range adaptors
**Workaround**: Implement distance matrix constructor

**Effort**: 2-4 weeks (manual graph construction)

---

### Sparse_rips_complex.h ⏳ PLANNED
**Lines**: ~250 | **Priority**: 🟡 P1 | **Status**: ⏳ After Rips

```cpp
class Sparse_rips_complex<Filtration_value>
  ⏳ Sparse version for large datasets (10K+ points)
  ⏳ Epsilon approximation
```

**Effort**: 1-2 weeks (after Rips fixed)

---

### Cech_complex.h ⏳ PLANNED
**Lines**: ~200 | **Priority**: 🟢 P2 | **Status**: ⏳ Planned

```cpp
class Cech_complex<SimplicialComplexForProximityGraph, ForwardPointRange>
  ⏳ Geometrically accurate (uses circumspheres)
  ⏳ Slower than Rips but theoretically important
```

**Effort**: 2-3 weeks

---

### Witness_complex.h ⏳ PLANNED
**Lines**: ~200 | **Priority**: 🟡 P1 | **Status**: ⏳ Planned

```cpp
class Witness_complex<Nearest_landmark_table>
class Euclidean_witness_complex<Kernel>
class Strong_witness_complex
class Euclidean_strong_witness_complex
```

**Use Case**: Large point clouds with landmarks
**Effort**: 2-3 weeks

---

### Bitmap_cubical_complex.h ⏳ PLANNED
**Lines**: 450 | **Priority**: 🟡 P1 | **Status**: ⏳ Planned

```cpp
class Bitmap_cubical_complex<T>
  ⏳ From images/volumetric data
  ⏳ 2D/3D grids
  ⏳ Grayscale → filtration
```

**Use Case**: Image analysis, medical imaging
**Effort**: 2-3 weeks

---

### Bitmap_cubical_complex_periodic_boundary_conditions_base.h ⏳ PLANNED
**Lines**: 579 | **Priority**: 🟢 P2 | **Status**: ⏳ After cubical

```cpp
// Periodic boundaries for cubical complexes
⏳ Toroidal topology
⏳ Material science applications
```

**Effort**: 1 week (after cubical)

---

### Tangential_complex.h 🔬 RESEARCH
**Lines**: 2021 (largest!) | **Priority**: ⚪ P3 | **Status**: 🔬 Complex

```cpp
class Tangential_complex<Kernel>
  🔬 Manifold reconstruction
  🔬 Requires exact kernel (GMP/MPFR)
  🔬 Very complex implementation
```

**Effort**: 6-8 weeks
**Challenge**: Heavy CGAL dependencies

---

### GIC.h (Graph Induced Complex / Mapper) ⏳ PLANNED
**Lines**: 1442 | **Priority**: 🟡 P1 | **Status**: ⏳ Planned

```cpp
class Cover_complex
  ⏳ Mapper algorithm
  ⏳ Topological data visualization
  ⏳ Cover-based complexes
```

**Use Case**: Exploratory data analysis
**Effort**: 4-6 weeks

---

### Flag_complex_edge_collapser.h ⏳ PLANNED
**Lines**: 337 | **Priority**: 🟢 P2 | **Status**: ⏳ Planned

```cpp
⏳ Edge collapse for optimization
⏳ Reduces complex size
⏳ Preserves homology
```

**Use Case**: Preprocessing large complexes
**Effort**: 1-2 weeks

---

## 2. Persistence Computation (Core)

### Persistent_cohomology.h ✅ DONE
**Lines**: 740 | **Priority**: 🔴 P0 | **Status**: ✅ Implemented

```cpp
class Persistent_cohomology<SimplexTree, CoefficientField>
  ✅ init_coefficients(p)
  ✅ compute_persistent_cohomology(min_persistence)
  ✅ get_persistence()
  ✅ intervals_in_dimension(dim)
  ⏳ persistence_pairs() // With simplex representatives
  ⏳ cofaces_of_persistence_pairs()
```

**Implemented**: Basic persistence, Betti numbers
**TODO**: Simplex representatives, coface representatives

---

### Simplex_tree.h 🚧 PARTIAL
**Lines**: 2601 (2nd largest!) | **Priority**: 🔴 P0 | **Status**: 🚧 Internal use

```cpp
class Simplex_tree<SimplexTreeOptions>
  ✅ insert_simplex_and_subfaces()
  ✅ num_vertices(), num_simplices(), dimension()
  ✅ filtration()
  ⏳ expansion(dim) // Expand to dimension
  ⏳ prune_above_filtration()
  ⏳ make_filtration_non_decreasing()
  ⏳ find()
  ⏳ Public API exposure
```

**Current**: Used internally by other modules
**TODO**: Expose as standalone module for custom complexes

**Effort**: 2-3 weeks for full public API

---

## 3. Persistence Distances

### Bottleneck.h ⏳ PLANNED
**Lines**: ~150 | **Priority**: 🔴 P0 | **Status**: ⏳ Next priority

```cpp
double bottleneck_distance(diagram1, diagram2, epsilon=0)
```

**Dependencies**: Hera library (header-only)
**Effort**: 1-2 weeks

---

### Sliced_Wasserstein.h ⏳ PLANNED
**Lines**: 380 | **Priority**: 🔴 P0 | **Status**: ⏳ Next priority

```cpp
double sliced_wasserstein_distance(diagram1, diagram2, num_directions)
```

**Effort**: 1-2 weeks

---

### Persistence_intervals_with_distances.h ⏳ PLANNED
**Lines**: ~200 | **Priority**: 🟡 P1

```cpp
// General distance framework
⏳ Various metrics
⏳ p-Wasserstein (p=1,2,∞)
```

**Effort**: 2 weeks

---

## 4. Persistence Representations

### Persistence_landscape.h ⏳ PLANNED
**Lines**: 1372 | **Priority**: 🟡 P1 | **Status**: ⏳ Planned

```cpp
class Persistence_landscape
  ⏳ Construct from diagram
  ⏳ value_at(k, t)
  ⏳ integral(), sup_norm()
  ⏳ Arithmetic operations
```

**Use Case**: ML features, functional data analysis
**Effort**: 2-3 weeks

---

### Persistence_landscape_on_grid.h ⏳ PLANNED
**Lines**: 1335 | **Priority**: 🟡 P1

```cpp
class Persistence_landscape_on_grid
  ⏳ Discretized version (faster)
  ⏳ Grid-based computation
```

**Effort**: 2 weeks

---

### Persistence_heat_maps.h ⏳ PLANNED
**Lines**: 993 | **Priority**: 🟡 P1

```cpp
class Persistence_heat_maps
  ⏳ Persistence images
  ⏳ Gaussian weighting
  ⏳ Export to arrays for ML
```

**Effort**: 2-3 weeks

---

### Persistence_vectors.h ⏳ PLANNED
**Lines**: 628 | **Priority**: 🟢 P2

```cpp
class Persistence_vectors
  ⏳ Vector representations
  ⏳ Statistical summaries
```

**Effort**: 1-2 weeks

---

### Persistence_intervals.h ⏳ PLANNED
**Lines**: 563 | **Priority**: 🟢 P2

```cpp
class Persistence_intervals
  ⏳ Interval representation
  ⏳ Barcode format
```

**Effort**: 1 week

---

## 5. Point Cloud Utilities

### choose_n_farthest_points.h ⏳ PLANNED
**Lines**: 371 | **Priority**: 🟡 P1 | **Status**: ⏳ Planned

```cpp
⏳ Farthest point sampling
⏳ Greedy landmark selection
```

**Use Case**: Subsampling, witness complex landmarks
**Effort**: 1 week

---

### pick_n_random_points.h ⏳ PLANNED
**Lines**: ~100 | **Priority**: 🟡 P1

```cpp
⏳ Random sampling
⏳ Simple point selection
```

**Effort**: 1 week

---

### sparsify_point_set.h ⏳ PLANNED
**Lines**: ~150 | **Priority**: 🟡 P1

```cpp
⏳ Min-distance sparsification
⏳ Greedy sparsification
```

**Effort**: 1 week

---

### Kd_tree_search.h ⏳ PLANNED
**Lines**: 373 | **Priority**: 🟡 P1

```cpp
class Kd_tree_search<Kernel>
  ⏳ k-NN queries
  ⏳ Range search
```

**Dependencies**: CGAL kd-tree
**Effort**: 2 weeks

---

### random_point_generators.h ⏳ PLANNED
**Lines**: 517 | **Priority**: 🟢 P2

```cpp
⏳ Generate test point clouds
⏳ Various distributions
```

**Effort**: 1 week

---

## 6. I/O and Utilities

### distance_functions.h ⏳ PLANNED
**Lines**: ~200 | **Priority**: 🟡 P1

```cpp
⏳ Euclidean_distance
⏳ Various metrics
⏳ Distance matrix utilities
```

**Effort**: 1 week

---

### read_persistence_from_file.h ⏳ PLANNED
**Lines**: ~100 | **Priority**: 🟢 P2

```cpp
⏳ Load persistence diagrams
⏳ Standard formats
```

**Effort**: 1 week

---

### writing_persistence_to_file.h ⏳ PLANNED
**Lines**: ~100 | **Priority**: 🟢 P2

```cpp
⏳ Export persistence diagrams
⏳ Standard formats
```

**Effort**: 1 week

---

### Points_off_io.h ✅ AVAILABLE
**Lines**: ~150 | **Priority**: 🟢 P2

Used internally for reading OFF files

---

## 7. Advanced/Specialized Modules

### Skeleton_blocker modules (6 files) ⚪ P3
**Total Lines**: ~3000+ | **Status**: 🔬 Complex

```cpp
// Skeleton-blocker data structure (alternative to Simplex_tree)
⏳ Skeleton_blocker_complex
⏳ Skeleton_blocker_simplifiable_complex
⏳ Skeleton_blocker_contractor
```

**Note**: Alternative data structure, low priority
**Effort**: 8+ weeks

---

### Coxeter_triangulation modules ⚪ P3
**Lines**: 500+ | **Status**: 🔬 Research

```cpp
⏳ Manifold triangulation
⏳ Requires heavy CGAL
```

**Effort**: 6+ weeks

---

### PSSK.h ⚪ P3
**Lines**: ~200 | **Status**: 🔬 Research

```cpp
⏳ Proximity structure for kernel density
```

**Effort**: 2-3 weeks

---

## Implementation Roadmap

### Phase 1: Foundation ✅ COMPLETE (Q1 2025)
**Status**: 2/3 complete

- ✅ Alpha_complex
- ✅ Persistent_cohomology
- ❌ Rips_complex (blocked - needs fix)

**Next**: Fix Rips complex with distance matrix approach

---

### Phase 2: Core TDA (Q2 2025)
**Focus**: Essential persistence analysis

**Priority Order**:
1. 🔴 Fix Rips_complex (distance matrix) - 3 weeks
2. 🔴 Bottleneck distance - 2 weeks
3. 🔴 Sliced Wasserstein distance - 2 weeks
4. 🟡 Simplex_tree public API - 2 weeks
5. 🟡 Point cloud subsampling - 1 week
   - choose_n_farthest_points
   - pick_n_random_points
   - sparsify_point_set

**Total**: 10 weeks

---

### Phase 3: Representations & Advanced Complexes (Q3 2025)
**Focus**: ML features and additional complexes

**Priority Order**:
1. 🟡 Persistence_landscape - 3 weeks
2. 🟡 Persistence_heat_maps (images) - 2 weeks
3. 🟡 Witness_complex - 3 weeks
4. 🟡 Bitmap_cubical_complex - 3 weeks
5. 🟢 Persistence_vectors - 2 weeks

**Total**: 13 weeks

---

### Phase 4: Optimization & Utilities (Q4 2025)
**Focus**: Performance and usability

**Priority Order**:
1. 🟡 Sparse_rips_complex - 2 weeks
2. 🟡 Kd_tree_search - 2 weeks
3. 🟢 Flag_complex_edge_collapser - 2 weeks
4. 🟢 Cech_complex - 3 weeks
5. 🟢 Distance utilities - 1 week
6. 🟡 GIC (Mapper) - 4 weeks

**Total**: 14 weeks

---

### Phase 5: Advanced Features (2026)
**Focus**: Specialized and research features

1. ⚪ Alpha_complex_3d (exact) - 3 weeks
2. ⚪ Tangential_complex - 6 weeks
3. ⚪ Persistence_landscape_on_grid - 2 weeks
4. ⚪ Cubical periodic boundaries - 1 week
5. ⚪ Skeleton_blocker (if needed) - 8 weeks

---

## Summary Statistics

### Module Count by Status
- ✅ **Implemented**: 2 (Alpha_complex, Persistent_cohomology)
- 🚧 **Partial**: 1 (Simplex_tree - internal only)
- ❌ **Blocked**: 1 (Rips_complex)
- ⏳ **Planned**: 25+
- 🔬 **Research**: 5+

### Module Count by Priority
- 🔴 **P0 Critical**: 6 modules
- 🟡 **P1 Important**: 15 modules
- 🟢 **P2 Nice-to-have**: 10 modules
- ⚪ **P3 Future**: 8+ modules

### Coverage Goals
- ✅ **Current**: 5% (2/40 major modules)
- 🎯 **Q2 2025**: 20% (8/40)
- 🎯 **Q3 2025**: 40% (16/40)
- 🎯 **Q4 2025**: 60% (24/40)
- 🎯 **2026**: 80% (32/40)

### Effort Estimates
- **Completed**: ~6 weeks
- **Phase 2**: 10 weeks
- **Phase 3**: 13 weeks
- **Phase 4**: 14 weeks
- **Phase 5**: 20+ weeks
- **Total**: ~63 weeks (15 months)

---

## Technical Challenges by Module

### HIGH Complexity (6+ weeks each)
- Tangential_complex (CGAL exact kernel)
- Skeleton_blocker (alternative data structure)
- GIC/Mapper (complex algorithm)

### MEDIUM Complexity (2-4 weeks each)
- Rips_complex (Boost compatibility)
- Witness complexes (landmark selection)
- Persistence representations (landscapes, images)
- Cubical complex (multi-dimensional grids)

### LOW Complexity (1-2 weeks each)
- Point cloud utilities (sampling, distances)
- Bottleneck/Wasserstein (Hera library)
- Simple I/O utilities
- Edge collapse

---

## Dependencies Assessment

### ✅ WASM-Ready (Header-only)
- CGAL Epick_d (inexact kernel) ✅
- Boost headers (most) ✅
- Eigen3 ✅
- Hera (bottleneck/Wasserstein) ✅

### ⚠️ Challenging
- CGAL exact kernels (GMP/MPFR)
- Boost range adaptors (current blocker)
- TBB (threading - can use Web Workers)

### ❌ Cannot Port
- Qt dependencies (visualization)
- Native file I/O (can adapt for browser)

---

## Next Immediate Actions

### Week 1-3: Fix Rips Complex
1. Implement distance matrix constructor
2. Manual edge graph construction
3. Validate against Python GUDHI
4. Write tests

### Week 4-6: Bottleneck & Wasserstein
1. Port Hera library functions
2. Implement bottleneck_distance()
3. Implement sliced_wasserstein_distance()
4. Create tests and demos

### Week 7-9: Simplex Tree Public API
1. Expose construction methods
2. Add query methods
3. Add modification methods
4. TypeScript wrapper

### Week 10: Point Cloud Utilities
1. Farthest point sampling
2. Random sampling
3. Sparsification
4. Tests

**Target**: 20% coverage by end of Q2 2025
