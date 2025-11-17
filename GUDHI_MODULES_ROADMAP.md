# GUDHI Modules → WASM Porting Roadmap

Complete plan for porting GUDHI library functions to WebAssembly, organized by GUDHI modules.

## Module Priority

- 🔴 **P0 Critical**: Core TDA, widely used, high impact
- 🟡 **P1 Important**: Common workflows, good WASM compatibility
- 🟢 **P2 Nice-to-have**: Specialized features, advanced functionality
- ⚪ **P3 Future**: Research features, complex dependencies

## Implementation Status

- ✅ **Done**: Working in WASM
- 🚧 **In Progress**: Partially implemented
- ❌ **Blocked**: Technical issues
- ⏳ **Planned**: On roadmap
- 🔬 **Research**: Needs investigation

---

## 1. Simplicial Complex Construction

### 1.1 Alpha_complex 🔴 P0
**GUDHI Module**: `gudhi/Alpha_complex.h`
**Status**: ✅ Implemented (3D weighted)

**Functions**:
```cpp
// From GUDHI Alpha_complex
class Alpha_complex<Kernel> {
  ✅ create_complex(Simplex_tree&, double max_alpha_square)
  ⏳ create_complex(Simplex_tree&) // Periodic version
  ⏳ get_point(vertex_handle) // Get point coordinates
};
```

**Priorities**:
1. ⏳ 2D support
2. ⏳ Arbitrary dimension support
3. ⏳ Periodic boundary conditions
4. ⏳ Exact kernel (requires GMP/MPFR)

---

### 1.2 Rips_complex 🔴 P0
**GUDHI Module**: `gudhi/Rips_complex.h`
**Status**: ❌ Blocked (Boost compatibility)

**Functions**:
```cpp
// From GUDHI Rips_complex
class Rips_complex<Filtration_value> {
  ❌ create_complex(Simplex_tree&, int dim_max) // Point cloud
  ⏳ create_complex(Simplex_tree&, int dim_max) // Distance matrix
};

// Sparse Rips for large datasets
class Sparse_rips_complex {
  ⏳ create_complex(Simplex_tree&, int dim_max, double epsilon)
};
```

**Blocking Issue**: `Simplex_tree::insert_graph()` uses Boost range adaptors incompatible with Emscripten

**Alternative Implementation Plan**:
1. Distance matrix constructor (avoids Boost adaptors)
2. Manual edge graph construction
3. Sparse Rips optimization

**Priorities**:
1. ⏳ Distance matrix version
2. ⏳ Point cloud version (manual construction)
3. ⏳ Sparse Rips complex

---

### 1.3 Witness_complex 🟡 P1
**GUDHI Module**: `gudhi/Witness_complex.h`
**Status**: ⏳ Planned

**Functions**:
```cpp
// From GUDHI Witness_complex
class Witness_complex<Nearest_landmark_table> {
  ⏳ create_complex(Simplex_tree&, double max_alpha_square, unsigned limit_dimension)
};

class Euclidean_witness_complex<Kernel> {
  ⏳ create_complex(Simplex_tree&, double max_alpha_square, unsigned limit_dimension)
};

// Lazy witness
class Lazy_witness_complex {
  ⏳ create_complex(Simplex_tree&, double max_alpha_square, unsigned limit_dimension)
};
```

**Use Cases**:
- Large point clouds (landmarks reduce complexity)
- Manifold learning

**Estimated Effort**: 2-3 weeks

---

### 1.4 Cubical_complex 🟡 P1
**GUDHI Module**: `gudhi/Bitmap_cubical_complex.h`
**Status**: ⏳ Planned

**Functions**:
```cpp
// From GUDHI Bitmap_cubical_complex
class Bitmap_cubical_complex<T> {
  ⏳ Bitmap_cubical_complex(vector<unsigned> dimensions, vector<T> data)
  ⏳ Bitmap_cubical_complex(const char* perseus_file)
  ⏳ dimension() const
  ⏳ num_simplices() const
  ⏳ filtration_simplex_range()
};

// With periodic boundaries
class Bitmap_cubical_complex_periodic_boundary_conditions<T> {
  ⏳ // Same interface as above
};
```

**Use Cases**:
- Image analysis (grayscale → filtration)
- Volumetric data (3D medical imaging)
- Material science

**Estimated Effort**: 2-3 weeks

---

### 1.5 Cech_complex 🟢 P2
**GUDHI Module**: `gudhi/Cech_complex.h`
**Status**: ⏳ Planned

**Functions**:
```cpp
// From GUDHI Cech_complex
class Cech_complex<Kernel> {
  ⏳ create_complex(Simplex_tree&, int dim_max)
};
```

**Notes**:
- Geometrically accurate (balls instead of edges)
- More expensive than Rips
- Useful for specific theoretical guarantees

**Estimated Effort**: 2-3 weeks

---

### 1.6 Tangential_complex 🟢 P2
**GUDHI Module**: `gudhi/Tangential_complex.h`
**Status**: ⏳ Planned (complex dependencies)

**Functions**:
```cpp
// From GUDHI Tangential_complex
class Tangential_complex<Kernel> {
  ⏳ compute_tangential_complex()
  ⏳ create_complex(Simplex_tree&)
};
```

**Dependencies**: CGAL exact kernel (GMP/MPFR)

**Use Cases**:
- Manifold reconstruction
- Surface reconstruction from point clouds

**Estimated Effort**: 4-6 weeks

---

### 1.7 Edge_collapse 🟢 P2
**GUDHI Module**: `gudhi/Edge_collapse.h`
**Status**: ⏳ Planned

**Functions**:
```cpp
// From GUDHI Edge_collapse
class Edge_collapse {
  ⏳ filtered_edge_collapse(Flag_complex_edge_range)
  ⏳ // Reduces complex size while preserving homology
};
```

**Use Cases**:
- Optimization before persistence computation
- Large dataset preprocessing

**Estimated Effort**: 1-2 weeks

---

## 2. Persistent Homology & Cohomology

### 2.1 Persistent_cohomology 🔴 P0
**GUDHI Module**: `gudhi/Persistent_cohomology.h`
**Status**: ✅ Implemented

**Functions**:
```cpp
// From GUDHI Persistent_cohomology
class Persistent_cohomology<SimplexTreeOptions, CoefficientField> {
  ✅ init_coefficients(int p)  // Field Z/pZ
  ✅ compute_persistent_cohomology(double min_persistence)
  ✅ get_persistence()  // All pairs
  ✅ intervals_in_dimension(int dimension)
  ⏳ persistence_pairs()  // With simplex representatives
  ⏳ cofaces_of_persistence_pairs()
  ⏳ write_output_diagram(ostream&)
};
```

**Implemented**:
- ✅ Basic persistence computation
- ✅ Betti numbers
- ✅ Filtration-based queries

**TODO**:
- ⏳ Simplex representatives for generators
- ⏳ Coface representatives
- ⏳ Standard output formats

---

## 3. Simplex Tree Data Structure

### 3.1 Simplex_tree 🔴 P0
**GUDHI Module**: `gudhi/Simplex_tree.h`
**Status**: 🚧 Partial (internal use)

**Functions**:
```cpp
// From GUDHI Simplex_tree
class Simplex_tree<SimplexTreeOptions> {
  // Construction
  ✅ insert_simplex_and_subfaces(Simplex_handle, Filtration_value)
  ⏳ insert_simplex(Simplex_handle, Filtration_value)
  ⏳ assign_filtration(Simplex_handle, Filtration_value)

  // Queries
  ✅ num_vertices()
  ✅ num_simplices()
  ✅ dimension()
  ✅ filtration(Simplex_handle)
  ⏳ find(Simplex_handle)
  ⏳ simplex_vertex_range(Simplex_handle)
  ⏳ boundary_simplex_range(Simplex_handle)
  ⏳ filtration_simplex_range()
  ⏳ skeleton_simplex_range(int dim)

  // Operations
  ⏳ expansion(int dim)  // Expand to dimension
  ⏳ prune_above_filtration(Filtration_value)
  ⏳ make_filtration_non_decreasing()
  ⏳ reset_filtration(Filtration_value, int dim)
};
```

**Priority**:
Should expose as standalone module for custom complex construction

**Estimated Effort**: 2-3 weeks for full API

---

## 4. Persistence Distances

### 4.1 Bottleneck Distance 🔴 P0
**GUDHI Module**: `gudhi/Bottleneck.h`
**Status**: ⏳ Planned

**Functions**:
```cpp
// From GUDHI Bottleneck
namespace Gudhi {
  namespace persistence_diagram {
    ⏳ double bottleneck_distance(
        const Persistence_intervals& interval1,
        const Persistence_intervals& interval2,
        double epsilon = 0.0  // Approximation
    );
  }
}
```

**Dependencies**: Hera library (header-only, should work with WASM)

**Use Cases**:
- Diagram comparison
- Stability analysis
- Statistical TDA

**Estimated Effort**: 1-2 weeks

---

### 4.2 Wasserstein Distance 🔴 P0
**GUDHI Module**: Via Hera
**Status**: ⏳ Planned

**Functions**:
```cpp
// Using Hera library
⏳ double wasserstein_distance(
    const Persistence_diagram& dgm1,
    const Persistence_diagram& dgm2,
    double q  // q-Wasserstein (q=1,2,infinity)
);
```

**Dependencies**: Hera library

**Estimated Effort**: 1-2 weeks

---

## 5. Point Cloud Utilities

### 5.1 Subsampling 🟡 P1
**GUDHI Module**: `gudhi/Subsampling.h`
**Status**: ⏳ Planned

**Functions**:
```cpp
// From GUDHI Subsampling
namespace Gudhi {
  namespace subsampling {
    ⏳ choose_n_farthest_points(Point_range, unsigned nb_points, unsigned starting_point)
    ⏳ pick_n_random_points(Point_range, unsigned nb_points)
    ⏳ sparsify_point_set(Point_range, double min_squared_dist)
  }
}
```

**Use Cases**:
- Reduce dataset size
- Landmark selection for Witness complex
- Preprocessing large point clouds

**Estimated Effort**: 1 week

---

### 5.2 Spatial Searching 🟡 P1
**GUDHI Module**: `gudhi/Spatial_searching.h`
**Status**: ⏳ Planned

**Functions**:
```cpp
// From GUDHI Spatial_searching
class Spatial_searching<Kernel> {
  ⏳ k_nearest_neighbors(Point, k)
  ⏳ incremental_nearest_neighbors(Point)
  ⏳ all_near_neighbors(Point_range, double radius)
};
```

**Dependencies**: CGAL kd-tree

**Estimated Effort**: 2-3 weeks

---

### 5.3 Tangent Space Estimation 🟢 P2
**GUDHI Module**: `gudhi/Tangent_space.h`
**Status**: ⏳ Planned

**Functions**:
```cpp
// From GUDHI tangent_space
⏳ compute_tangent_space(Point, Point_range neighbors, unsigned intrinsic_dim)
```

**Use Cases**:
- Manifold learning
- Local dimension estimation

**Estimated Effort**: 2 weeks

---

## 6. Persistence Representations

### 6.1 Persistence Landscapes 🟡 P1
**GUDHI Module**: Custom (not in standard GUDHI)
**Status**: ⏳ Planned

**Functions**:
```cpp
// Custom implementation
class PersistenceLandscape {
  ⏳ PersistenceLandscape(vector<PersistencePair>)
  ⏳ value_at(int k, double t)  // k-th landscape at t
  ⏳ integral()
  ⏳ sup_norm()
  ⏳ distance(const PersistenceLandscape&)
  ⏳ operator+(const PersistenceLandscape&)
  ⏳ operator*(double scalar)
};
```

**Use Cases**:
- Machine learning features
- Statistical analysis
- Functional data analysis

**Estimated Effort**: 2-3 weeks

---

### 6.2 Persistence Images 🟡 P1
**GUDHI Module**: Custom
**Status**: ⏳ Planned

**Functions**:
```cpp
// Custom implementation
class PersistenceImage {
  ⏳ PersistenceImage(vector<PersistencePair>, int resolution, double sigma)
  ⏳ to_array()  // Export to 2D array
  ⏳ distance(const PersistenceImage&)
};
```

**Use Cases**:
- Deep learning features
- Image-based ML pipelines

**Estimated Effort**: 2 weeks

---

### 6.3 Persistence Statistics 🟢 P2
**GUDHI Module**: Custom
**Status**: ⏳ Planned

**Functions**:
```cpp
// Statistical summaries
⏳ compute_silhouette(vector<PersistencePair>)
⏳ compute_entropy(vector<PersistencePair>)
⏳ compute_amplitude(vector<PersistencePair>)
⏳ compute_life_expectancy(vector<PersistencePair>)
```

**Estimated Effort**: 1 week

---

## 7. Advanced Features

### 7.1 Cover Complexes (Mapper) 🟡 P1
**GUDHI Module**: `gudhi/Cover_complex.h`
**Status**: ⏳ Planned

**Functions**:
```cpp
// From GUDHI Cover_complex
class Cover_complex {
  ⏳ set_cover(Cover&)
  ⏳ set_function(Function&)
  ⏳ create_complex(Simplex_tree&)
  ⏳ compute_pca_projection()
  ⏳ find_simplices()
};
```

**Use Cases**:
- Exploratory data analysis
- Visualization
- Clustering analysis

**Estimated Effort**: 4-6 weeks

---

### 7.2 Graph Induced Complex 🟢 P2
**GUDHI Module**: `gudhi/Flag_complex_sparse_matrix.h`
**Status**: ⏳ Planned

**Functions**:
```cpp
// From GUDHI Flag_complex
class Flag_complex_sparse_matrix {
  ⏳ create_complex(Simplex_tree&, int dim_max)
};
```

**Use Cases**:
- Network analysis
- Graph TDA

**Estimated Effort**: 2-3 weeks

---

### 7.3 Collapse Operations 🟢 P2
**GUDHI Module**: `gudhi/Collapse/`
**Status**: ⏳ Planned

**Functions**:
```cpp
// Strong collapse
⏳ edge_collapse(Simplicial_complex&)
⏳ strong_collapse(Simplicial_complex&)
```

**Estimated Effort**: 2 weeks

---

## 8. Special Topics

### 8.1 Zigzag Persistence ⚪ P3
**GUDHI Module**: Not in standard GUDHI
**Status**: 🔬 Research

**Functions**:
```cpp
// Requires external library or custom implementation
⏳ compute_zigzag_persistence(vector<Simplex_tree>)
```

**Use Cases**:
- Time-varying data
- Sliding window analysis

**Estimated Effort**: 6-8 weeks (research project)

---

### 8.2 Multiparameter Persistence ⚪ P3
**GUDHI Module**: Experimental
**Status**: 🔬 Research

**Functions**:
```cpp
// Research area - limited support
⏳ compute_multiparameter_persistence()
```

**Estimated Effort**: 8-12 weeks (research project)

---

## Implementation Timeline

### Q1 2025: Foundation (Complete)
- ✅ Alpha Complex
- ✅ Persistent Cohomology
- ✅ Simplex Tree (internal)
- 🚧 Rips Complex (blocked)

### Q2 2025: Core TDA
- Fix Rips Complex compatibility
- Bottleneck & Wasserstein distances
- Simplex Tree public API
- Point cloud subsampling

### Q3 2025: Representations & Complexes
- Persistence Landscapes
- Persistence Images
- Witness Complex
- Cubical Complex

### Q4 2025: Advanced Features
- Cover Complex (Mapper)
- Spatial searching
- Tangential Complex
- Edge collapse

### 2026: Specialized Features
- Čech Complex
- Graph-induced complexes
- Research features (Zigzag, etc.)

---

## Module Bundle Strategy

Instead of one large WASM file, create modular builds:

1. **Core Bundle** (~600KB)
   - Alpha Complex
   - Persistent Cohomology
   - Simplex Tree

2. **Extended Bundle** (~800KB)
   - Core + Rips
   - Core + Witness
   - Core + Cubical

3. **Analysis Bundle** (~400KB)
   - Bottleneck Distance
   - Wasserstein Distance
   - Persistence Images

4. **Full Bundle** (~1.5MB)
   - All modules combined

---

## Testing Strategy

For each module:

### 1. Ground Truth Generation
```python
# Generate reference data from Python GUDHI
import gudhi
import json

def generate_ground_truth():
    # ... use GUDHI to compute expected results
    return json.dumps(results)
```

### 2. TypeScript Tests
```typescript
import { test } from 'node:test';
import groundTruth from './ground_truth.json';

test('Module matches GUDHI output', async () => {
  const result = await wasmModule.compute(...);
  assert.deepEqual(result, groundTruth.expected);
});
```

### 3. Edge Cases
- Empty input
- Single point
- Degenerate cases
- Large datasets (performance)

---

## Success Metrics

### Coverage Goals
- ✅ Q1 2025: 15% of GUDHI (2/14 major modules)
- 🎯 Q2 2025: 35% (5/14 modules)
- 🎯 Q4 2025: 65% (9/14 modules)
- 🎯 2026: 85% (12/14 modules)

### Performance Targets
- 🎯 <2x slowdown vs native GUDHI
- 🎯 <100ms initialization
- 🎯 Handle 10K point datasets

### Bundle Size Targets
- ✅ Core: <700KB ✅ (609KB achieved)
- 🎯 Extended: <1MB
- 🎯 Full: <2MB

---

## Priority Function List

### Must Have (Next 3 Months)
1. ✅ Alpha Complex
2. ❌ Rips Complex (fix blocking issue)
3. ✅ Persistent Cohomology
4. ⏳ Bottleneck Distance
5. ⏳ Wasserstein Distance
6. ⏳ Simplex Tree (public API)
7. ⏳ Point cloud subsampling

### Should Have (6 Months)
8. ⏳ Witness Complex
9. ⏳ Cubical Complex
10. ⏳ Persistence Images
11. ⏳ Persistence Landscapes
12. ⏳ Spatial searching

### Nice to Have (12 Months)
13. ⏳ Čech Complex
14. ⏳ Cover Complex (Mapper)
15. ⏳ Tangential Complex
16. ⏳ Edge collapse
17. ⏳ Graph-induced complex

---

## Notes

- All module names follow GUDHI conventions exactly
- Each module gets comprehensive TypeScript types
- Ground truth validation against Python GUDHI
- Modular build system for optimal bundle sizes
- Focus on browser compatibility and performance
