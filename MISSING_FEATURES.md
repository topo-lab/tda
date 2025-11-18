# Missing GUDHI Features

This document lists GUDHI features not yet implemented in the WebAssembly module.

## ✅ Currently Implemented

### Simplicial Complexes
- ✅ Alpha Complex (weighted & unweighted, 3D)
- ✅ Rips Complex (point clouds & distance matrices)
- ✅ Čech Complex (arbitrary dimension)
- ✅ Cubical Complex (1D, 2D, 3D)

### Persistent Homology
- ✅ Persistent Cohomology computation
- ✅ Betti number computation
- ✅ Filtration analysis
- ✅ Simplex tracking

### Distance Metrics
- ✅ Bottleneck distance
- ✅ Wasserstein distance (greedy approximation)

### Persistence Representations
- ✅ Betti curves
- ✅ Persistence landscapes
- ✅ Persistence images

## ❌ Not Yet Implemented

### Simplicial Complexes

#### 1. **Witness Complex** (High Priority)
- **Files**: `Euclidean_witness_complex.h`, `Witness_complex.h`
- **Use Case**: Efficient approximation for large point clouds using landmarks
- **Difficulty**: Medium
- **Dependencies**: Distance computations, simplex tree

#### 2. **Strong Witness Complex** (High Priority)
- **Files**: `Euclidean_strong_witness_complex.h`, `Strong_witness_complex.h`
- **Use Case**: Stronger variant of witness complex
- **Difficulty**: Medium
- **Dependencies**: Witness complex base

#### 3. **Tangential Complex** (Low Priority - Very Complex)
- **Files**: `Tangential_complex.h`
- **Use Case**: Manifold reconstruction from point clouds
- **Difficulty**: Very High (intricate CGAL dependencies, geometric predicates)
- **Dependencies**: Advanced CGAL geometry, requires exact arithmetic

#### 4. **Sparse Rips Complex** (Medium Priority)
- **Files**: `Sparse_rips_complex.h`
- **Use Case**: Memory-efficient Rips complex for large datasets
- **Difficulty**: Medium
- **Dependencies**: Edge collapse, graph algorithms

#### 5. **Flag Complex with Edge Collapser** (Medium Priority)
- **Files**: `Flag_complex_edge_collapser.h`
- **Use Case**: Efficient Rips complex via edge collapse
- **Difficulty**: Medium
- **Dependencies**: Graph matching algorithms

#### 6. **Periodic Cubical Complex** (Low Priority)
- **Files**: `Bitmap_cubical_complex_periodic_boundary_conditions_base.h`
- **Use Case**: Cubical complexes with periodic boundary conditions
- **Difficulty**: Medium
- **Dependencies**: Cubical complex base

### Advanced Algorithms

#### 7. **Edge Collapse** (High Priority)
- **Files**: `Edge_contraction.h`
- **Use Case**: Simplification while preserving topology
- **Difficulty**: Medium
- **Dependencies**: Graph algorithms

#### 8. **Sliced Wasserstein Distance** (Medium Priority)
- **Files**: `Sliced_Wasserstein.h`
- **Use Case**: Fast approximation of Wasserstein distance
- **Difficulty**: Low-Medium
- **Dependencies**: Basic linear algebra

#### 9. **Graph Induced Complex (GIC/Mapper)** (Medium Priority)
- **Files**: `GIC.h`
- **Use Case**: Mapper algorithm for visualization and clustering
- **Difficulty**: Medium
- **Dependencies**: Clustering, cover computations

### Persistence Representations (Additional)

#### 10. **Persistence Heat Maps** (Low Priority)
- **Use Case**: Another 2D representation method
- **Difficulty**: Low
- **Dependencies**: Similar to persistence images

#### 11. **Persistence Silhouettes** (Low Priority)
- **Use Case**: Statistical summaries of persistence diagrams
- **Difficulty**: Low
- **Dependencies**: Basic statistics

#### 12. **Persistence Vectors** (Low Priority)
- **Use Case**: Fixed-length vector representations
- **Difficulty**: Low
- **Dependencies**: Discretization methods

### Utility Functions

#### 13. **Point Sampling Algorithms** (Medium Priority)
- **Files**: `choose_n_farthest_points.h`, `pick_n_random_points.h`, `sparsify_point_set.h`
- **Use Case**: Preprocessing for large point clouds
- **Difficulty**: Low-Medium
- **Dependencies**: Distance computations

#### 14. **Subsampling/Sparsification** (Medium Priority)
- **Files**: `sparsify_point_set.h`
- **Use Case**: Reduce point cloud size while preserving topology
- **Difficulty**: Medium
- **Dependencies**: Distance computations, geometric algorithms

### Advanced Persistent Homology

#### 15. **Zigzag Persistence** (Very Low Priority - Research Level)
- **Use Case**: Time-varying topology
- **Difficulty**: Very High
- **Dependencies**: Advanced persistence algorithms

#### 16. **Multi-field Persistence** (Low Priority)
- **Use Case**: Persistence over multiple coefficient fields simultaneously
- **Difficulty**: High
- **Dependencies**: Modified persistence algorithm

#### 17. **Persistent Cohomology with Torsion** (Very Low Priority)
- **Use Case**: Detect torsion in homology
- **Difficulty**: Very High
- **Dependencies**: Advanced algebra

### Geometric Algorithms

#### 18. **Alpha Shapes** (Medium Priority)
- **Use Case**: Extract geometric shapes from alpha complex
- **Difficulty**: Medium
- **Dependencies**: Alpha complex, CGAL geometry

#### 19. **Delaunay Triangulation** (Low Priority)
- **Use Case**: 2D/3D triangulation
- **Difficulty**: Medium-High
- **Dependencies**: CGAL triangulation, exact arithmetic

#### 20. **Coxeter Triangulation** (Very Low Priority)
- **Files**: `Coxeter_triangulation.h`
- **Use Case**: Manifold triangulation
- **Difficulty**: Very High
- **Dependencies**: Advanced CGAL

## Implementation Priority Ranking

### Tier 1 (High Value, Reasonable Effort)
1. **Witness Complex** - Essential for large-scale applications
2. **Edge Collapse** - Important for optimization
3. **Sliced Wasserstein** - Faster distance computations
4. **Point Sampling** - Useful preprocessing

### Tier 2 (Good Value, Medium Effort)
5. **Sparse Rips Complex** - Memory efficiency
6. **GIC/Mapper** - Popular visualization tool
7. **Alpha Shapes** - Geometric applications
8. **Flag Complex with Edge Collapser** - Efficiency improvement

### Tier 3 (Specialized Use Cases)
9. **Persistence Silhouettes** - Additional representations
10. **Subsampling** - Data reduction
11. **Periodic Cubical** - Specific image analysis needs

### Tier 4 (Research/Advanced)
12. **Tangential Complex** - Very complex, limited use
13. **Zigzag Persistence** - Research-level
14. **Multi-field Persistence** - Advanced algebra
15. **Coxeter Triangulation** - Highly specialized

## Technical Challenges

### WebAssembly Compatibility
- **Exact Arithmetic**: Some algorithms require GMP/MPFR (not in current build)
- **Memory Constraints**: Large data structures may hit browser limits
- **Threading**: Multi-threading not yet leveraged
- **File I/O**: No direct file access in browser

### Performance Considerations
- **Approximation Algorithms**: Some exact algorithms may be too slow in WASM
- **Greedy vs Optimal**: Trade-offs needed for real-time performance
- **Memory Growth**: Need careful memory management for large datasets

## Recommendations

### For Production Use
Focus on **Tier 1** features that provide immediate value with reasonable implementation effort.

### For Research Use
Consider **Tier 4** features only if specific research needs require them.

### Quick Wins
- Sliced Wasserstein (simple to implement, big performance gain)
- Point sampling utilities (low complexity, high utility)
- Persistence silhouettes (completes representation suite)

### Avoid (For Now)
- Tangential complex (too complex for WebAssembly)
- Zigzag persistence (research-level, limited demand)
- Exact arithmetic variants (requires GMP/MPFR compilation)

## Contributing

If you'd like to implement any of these features:
1. Check the GUDHI C++ documentation for the algorithm
2. Assess WebAssembly compatibility (memory, dependencies)
3. Start with Tier 1 features for maximum impact
4. Add comprehensive tests following existing patterns
5. Update this document when features are implemented
