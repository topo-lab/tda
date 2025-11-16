# GUDHI WASM Compilation Roadmap

This document outlines which GUDHI functions should be compiled to WebAssembly and their priority.

## Current Status

### ✅ Implemented
- **Weighted Alpha Complex (3D)** - Constructs alpha complex from 3D weighted points
  - Returns simplices with filtration values
  - Uses CGAL inexact kernel (Epick_d) to avoid GMP/MPFR

## High Priority Additions

### 1. Persistent Homology ⭐⭐⭐
**Why:** This is the killer feature that makes alpha complex useful for data analysis!

**Functions to add:**
```cpp
// Compute persistence from simplex tree
std::vector<PersistencePair> computePersistence(SimplexTree& tree);

// Get persistence pairs by dimension
std::vector<PersistencePair> getPersistencePairs(int dimension);

// Compute Betti numbers
std::vector<int> computeBettiNumbers(SimplexTree& tree);
```

**Implementation notes:**
- Use `gudhi/Persistent_cohomology.h`
- Return birth/death pairs
- Support coefficient field Z/2Z or Z/pZ
- No external dependencies required

**Benefit:** Users can compute topological features (connected components, loops, voids) from point clouds entirely in the browser!

### 2. Rips Complex ⭐⭐⭐
**Why:** Most commonly used complex in TDA, works with distance matrices

**Functions to add:**
```cpp
// From point cloud
std::vector<SimplexData> computeRipsComplex(
    const std::vector<double>& points,
    double max_edge_length,
    int max_dimension
);

// From distance matrix
std::vector<SimplexData> computeRipsComplexFromDistance(
    const std::vector<double>& distance_matrix,
    double max_edge_length,
    int max_dimension
);
```

**Implementation notes:**
- Use `gudhi/Rips_complex.h`
- Much faster than alpha complex for large datasets
- No CGAL dependency needed
- Great for high-dimensional data

**Benefit:** Enables TDA on arbitrary metric spaces, not just Euclidean point clouds

### 3. Persistence Diagram Utilities ⭐⭐
**Why:** Visualization and analysis of persistence results

**Functions to add:**
```cpp
// Compute bottleneck distance between diagrams
double computeBottleneckDistance(
    const std::vector<PersistencePair>& diagram1,
    const std::vector<PersistencePair>& diagram2
);

// Filter persistence pairs by lifetime
std::vector<PersistencePair> filterByLifetime(
    const std::vector<PersistencePair>& pairs,
    double min_lifetime
);

// Get persistence landscape for ML
std::vector<double> computePersistenceLandscape(
    const std::vector<PersistencePair>& pairs,
    int num_samples
);
```

**Implementation notes:**
- Use `gudhi/Bottleneck.h`
- Use `gudhi/Persistence_landscape.h`
- Pure computational algorithms

**Benefit:** Compare topological signatures, integrate with ML pipelines

## Medium Priority Additions

### 4. Witness Complex ⭐⭐
**Why:** Efficient for large point clouds using sparse landmark sets

**Functions to add:**
```cpp
std::vector<SimplexData> computeWitnessComplex(
    const std::vector<double>& witnesses,
    const std::vector<double>& landmarks,
    double max_alpha_square,
    int max_dimension
);
```

**Benefit:** Handle larger datasets by using sparse representations

### 5. Alpha Complex (2D) ⭐
**Why:** Many web applications work with 2D data (maps, images, etc.)

**Functions to add:**
```cpp
std::vector<SimplexData> computeWeightedAlphaComplex2D(
    const std::vector<double>& coords  // [x0, y0, w0, x1, y1, w1, ...]
);
```

**Benefit:** Faster computation for 2D use cases, useful for shape analysis

### 6. Subsampling Utilities ⭐
**Why:** Preprocess large point clouds before TDA

**Functions to add:**
```cpp
// Choose n farthest points
std::vector<int> chooseFarthestPoints(
    const std::vector<double>& points,
    int num_landmarks
);

// Random sampling
std::vector<int> randomSample(
    int num_points,
    int num_samples
);
```

**Benefit:** Enable progressive computation, handle large datasets

## Low Priority / Future Work

### 7. Cubical Complex
**Why:** For image analysis and grid-based data

**Functions to add:**
```cpp
std::vector<SimplexData> computeCubicalComplex(
    const std::vector<double>& grid_values,
    int dim_x, int dim_y, int dim_z
);
```

**Benefit:** Direct analysis of voxel/image data

### 8. Edge Collapse
**Why:** Simplify complexes while preserving homology

**Benefit:** Reduce computation time for persistence

### 9. Cech Complex
**Why:** More accurate coverage analysis than Rips

**Note:** Computationally expensive, Rips is usually sufficient

## Not Recommended for WASM

### ❌ Exact Arithmetic Functions
- Functions requiring GMP/MPFR (exact predicates)
- Rational number computations
- **Reason:** Large binary size, compilation complexity

### ❌ File I/O Functions
- Reading OFF/PLY files
- Large dataset loading
- **Reason:** Use JavaScript for file handling, pass data to WASM

### ❌ Visualization Functions
- Direct rendering/plotting
- **Reason:** Use JavaScript libraries (Plotly, Three.js, D3.js)

## Implementation Strategy

### Phase 1: Core TDA Pipeline (Next)
1. ✅ Alpha complex (done)
2. ➡️ **Persistent homology** (highest impact)
3. ➡️ **Rips complex** (most versatile)
4. ➡️ Basic persistence diagram utilities

**Goal:** Complete TDA pipeline in browser

### Phase 2: Analysis Tools
5. Bottleneck distance
6. Persistence landscapes/representations
7. Filtering/thresholding utilities

**Goal:** Enable statistical TDA

### Phase 3: Optimization
8. Witness complex
9. Subsampling
10. 2D alpha complex variants

**Goal:** Handle larger datasets

## Technical Considerations

### Memory Management
- All functions should use efficient move semantics
- Pre-allocate result vectors when size is known
- Use Emscripten's `ALLOW_MEMORY_GROWTH` for large datasets

### Numerical Precision
- Continue using inexact kernels (Epick_d) for WASM compatibility
- Document precision limitations
- For critical applications, note that exact arithmetic requires GMP/MPFR compilation

### Type Bindings
- Use `embind` for C++ ↔ JavaScript interop
- Create TypeScript definitions for all new functions
- Maintain type safety end-to-end

### Error Handling
- Throw informative exceptions from C++
- Catch and wrap in TypeScript layer
- Provide error codes for common issues

### Performance
- Benchmark against native GUDHI
- Target 70-90% of native performance
- Use Web Workers for long computations

## Testing Strategy

Each new function should have:
1. C++ unit tests (if possible without complex test framework)
2. JavaScript/TypeScript tests using Node.js test runner
3. Browser demo showing real-world usage
4. Performance benchmarks

## Documentation

Each addition should include:
1. JSDoc comments with examples
2. Demo HTML file showing usage
3. Update to README.md
4. Entry in CHANGELOG.md
5. TypeScript type definitions

## References

- [GUDHI Documentation](https://gudhi.inria.fr/doc/latest/)
- [Emscripten embind](https://emscripten.org/docs/porting/connecting_cpp_and_javascript/embind.html)
- [Persistent Homology Tutorial](https://www.mrzv.org/software/dionysus2/tutorial/index.html)
