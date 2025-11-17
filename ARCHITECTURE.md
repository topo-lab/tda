# GUDHI-WASM Architecture: Native vs WASM

## The Fundamental Problem

**Native GUDHI** uses C++ class-based APIs where objects are passed between functions by reference.

**WASM** requires crossing a C++↔JavaScript boundary where only **plain data** (not complex objects) can be transferred efficiently.

---

## Architecture Comparison

### Native GUDHI C++ (Class-Based API)

```cpp
#include <gudhi/Alpha_complex.h>
#include <gudhi/Simplex_tree.h>
#include <gudhi/Persistent_cohomology.h>

// Step 1: Create alpha complex object
std::vector<Weighted_point> points = {...};
Gudhi::alpha_complex::Alpha_complex<Kernel> alpha_complex(points);

// Step 2: Create simplex tree object
Gudhi::Simplex_tree<> simplex_tree;

// Step 3: Objects interact - simplex_tree is MODIFIED
alpha_complex.create_complex(simplex_tree);

// Step 4: Create persistence object that REFERENCES simplex_tree
Gudhi::persistent_cohomology::Persistent_cohomology<
    Gudhi::Simplex_tree<>,
    Gudhi::persistent_cohomology::Field_Zp
> persistence(simplex_tree);

// Step 5: Compute - modifies internal state
persistence.compute_persistent_cohomology();

// Step 6: Extract results - reads from internal state
auto pairs = persistence.get_persistence();
```

**Key Characteristics**:
- Objects passed by **reference** (`&` or `const&`)
- Objects **persist** across multiple function calls
- **Stateful** - objects maintain internal state
- **Zero-copy** - no data marshalling

---

### GUDHI-WASM (Functional/Data-Oriented API)

```cpp
// ============================================================================
// WASM MODULE: persistent_cohomology.cpp
// ============================================================================

// Data structures that can cross JS↔C++ boundary
struct SimplexData {
  std::vector<int> vertices;    // Plain data
  double filtration;            // Plain data
};

struct PersistencePair {
  int dimension;   // Plain data
  double birth;    // Plain data
  double death;    // Plain data
};

// Function 1: Compute alpha complex
// INPUT: Plain vector<double> from JavaScript
// OUTPUT: Plain vector<SimplexData> to JavaScript
std::vector<SimplexData> computeWeightedAlphaComplex3D(
    const std::vector<double>& coords) {  // ← JS array

    // INTERNAL: Create GUDHI objects (hidden from JS)
    std::vector<Weighted_point> points;
    for (size_t i = 0; i < coords.size(); i += 4) {
        points.emplace_back(
            Bare_point(3, &coords[i], &coords[i+3]),
            coords[i+3]  // weight
        );
    }

    // INTERNAL: Use GUDHI classes
    Alpha_complex alpha_complex(points);
    SimplexTree simplex_tree;  // Created here
    alpha_complex.create_complex(simplex_tree);

    // EXTRACT: Convert GUDHI objects to plain data
    std::vector<SimplexData> result;
    for (auto simplex : simplex_tree.filtration_simplex_range()) {
        std::vector<int> verts;
        for (auto vertex : simplex_tree.simplex_vertex_range(simplex)) {
            verts.push_back(vertex);
        }
        result.emplace_back(std::move(verts),
                           simplex_tree.filtration(simplex));
    }

    // simplex_tree is DESTROYED here
    return result;  // ← Plain data to JS
}

// Function 2: Compute persistence
// INPUT: Plain vector<SimplexData> from JavaScript
// OUTPUT: Plain vector<PersistencePair> to JavaScript
std::vector<PersistencePair> computePersistence(
    const std::vector<SimplexData>& simplices,  // ← JS array
    int coeff_field = 2) {

    // RECONSTRUCT: Build GUDHI objects from plain data
    SimplexTree simplex_tree;  // Created here
    for (const auto& simplex : simplices) {
        simplex_tree.insert_simplex_and_subfaces(
            simplex.vertices,
            simplex.filtration
        );
    }

    // INTERNAL: Use GUDHI classes
    Persistence persistence(simplex_tree);
    persistence.init_coefficients(coeff_field);
    persistence.compute_persistent_cohomology();

    // EXTRACT: Convert to plain data
    std::vector<PersistencePair> result;
    for (int dim = 0; dim <= simplex_tree.dimension(); ++dim) {
        auto intervals = persistence.intervals_in_dimension(dim);
        for (const auto& interval : intervals) {
            result.emplace_back(
                dim,
                std::get<0>(interval),  // birth
                std::get<1>(interval)   // death
            );
        }
    }

    // persistence and simplex_tree are DESTROYED here
    return result;  // ← Plain data to JS
}
```

**Key Characteristics**:
- Objects created **per function call**
- **Stateless** - no persistent objects across calls
- Data **serialized** at boundaries
- **Memory overhead** - data copying required

---

## The Critical Difference: Data Flow

### Native GUDHI: Reference-Based

```
┌─────────────┐
│ Points (C++)│
└──────┬──────┘
       ↓ pass by value
┌──────────────────┐
│ Alpha_complex    │
│ (owns points)    │
└──────┬───────────┘
       ↓ modifies (by reference)
┌──────────────────┐
│ Simplex_tree     │ ← Lives in memory
└──────┬───────────┘
       ↓ references
┌──────────────────┐
│ Persistence      │
│ (refs tree)      │
└──────┬───────────┘
       ↓ reads
   Results
```

**Memory**: All objects coexist in memory, passed by reference

---

### GUDHI-WASM: Serialize-Compute-Extract

```
JavaScript                  C++ WASM
─────────────────────────────────────────────────

Array<number>   ─────────→  vector<double>
  [x,y,z,w,...]              │
                             ↓ convert
                     Weighted_point objects
                             │
                             ↓ compute
                     Alpha_complex ─→ Simplex_tree
                             │                ↑
                             ↓ extract        │
                     vector<SimplexData>      │
                             │                │
Array<Simplex>  ←─────────  (tree destroyed) │
  [{verts,filt}]                              │
       │                                      │
       │ Next call                            │
       ↓                                      │
Array<Simplex>  ─────────→  vector<SimplexData>
                             │
                             ↓ reconstruct
                     Simplex_tree (new instance!)
                             │
                             ↓ compute
                     Persistence
                             │
                             ↓ extract
                     vector<PersistencePair>
                             │
Array<Pair>     ←─────────  (all destroyed)
```

**Memory**: Objects created, used, destroyed per function call

---

## Why This Architecture?

### Emscripten Limitations

**What Emscripten CAN transfer across JS↔C++ boundary**:
- ✅ Primitive types: `int`, `double`, `bool`
- ✅ `std::vector<T>` of primitives
- ✅ `std::string`
- ✅ Simple structs with primitive members
- ✅ Emscripten-bound classes (with manual bindings)

**What Emscripten CANNOT easily transfer**:
- ❌ Complex C++ objects (STL containers of containers)
- ❌ Template-heavy classes
- ❌ Objects with non-trivial destructors
- ❌ References and pointers
- ❌ GUDHI classes directly

### Example: Why We Can't Expose Simplex_tree Directly

**Attempt 1: Direct Binding (Won't Work)**
```cpp
// ❌ This DOESN'T work - too complex for Emscripten
EMSCRIPTEN_BINDINGS(my_module) {
    class_<Gudhi::Simplex_tree<>>("SimplexTree")
        .function("insert_simplex_and_subfaces",
                  &Gudhi::Simplex_tree<>::insert_simplex_and_subfaces)
        // ERROR: Template parameters, complex iterators, etc.
        ;
}
```

**Problem**: `Simplex_tree` uses:
- Template metaprogramming
- Complex STL iterators
- Boost concepts
- Non-trivial internal state

**Attempt 2: Wrapper Classes (Complex, Error-Prone)**
```cpp
// ⚠️ This COULD work but is complex
class SimplexTreeWrapper {
    Gudhi::Simplex_tree<> tree_;
public:
    void insertSimplex(std::vector<int> vertices, double filtration) {
        tree_.insert_simplex_and_subfaces(vertices, filtration);
    }
    // Need to wrap EVERY method manually...
};

EMSCRIPTEN_BINDINGS(my_module) {
    class_<SimplexTreeWrapper>("SimplexTree")
        .function("insertSimplex", &SimplexTreeWrapper::insertSimplex);
}
```

**Problems**:
- Must manually wrap every method
- Memory management issues (who owns the object?)
- JavaScript holds C++ pointers (dangerous)
- Lifetime management across async operations

**Attempt 3: Current Approach - Data Serialization (Clean)**
```cpp
// ✅ This works well - simple data structures
struct SimplexData {
    std::vector<int> vertices;
    double filtration;
};

std::vector<SimplexData> computeAlpha(...) {
    // Create tree internally
    SimplexTree tree;
    // ... compute ...
    // Extract to plain data
    std::vector<SimplexData> result;
    // ... serialize ...
    return result;  // Automatic Emscripten conversion
}
```

**Advantages**:
- Clean separation of concerns
- No memory management issues
- Works across async boundaries
- Type-safe on both sides

---

## Performance Implications

### Memory Overhead

**Native GUDHI**:
```
Simplex_tree memory: ~100MB (for 10K points)
Total: ~100MB
```

**GUDHI-WASM** (current approach):
```
Simplex_tree (C++): ~100MB
SimplexData array (C++): ~20MB (serialized)
SimplexData array (JS): ~20MB (copied to JS)
Total peak: ~140MB
After computation: ~20MB (only JS data remains)
```

**Memory penalty**: ~40% overhead during computation, but only temporary

### CPU Overhead

**Native GUDHI**:
- Zero-copy data access
- Direct iteration over internal structures

**GUDHI-WASM**:
- **Serialization cost**: ~10-20% overhead
- **Reconstruction cost**: ~10-20% overhead
- **Total**: ~20-40% slower than native

**BUT**: Still faster than pure JavaScript implementation by 10-100x!

### Optimization Strategies

**1. Batch Operations**
```cpp
// ❌ Bad: Multiple calls with serialization each time
for (auto& point : points) {
    auto result = computeAlpha({point});  // Serialize 10K times!
}

// ✅ Good: Single call with all data
auto result = computeAlpha(all_points);  // Serialize once
```

**2. Progressive Computation**
```cpp
// For large datasets, could expose streaming API
struct ComputeHandle {
    size_t compute_batch(size_t batch_size);
    std::vector<SimplexData> get_results();
};
```

**3. Memory Mapping** (future)
```cpp
// Use Emscripten's memory views for zero-copy (advanced)
// Requires careful memory management
```

---

## Alternative Architectures Considered

### Option 1: Full Class Binding (Rejected)
```cpp
// Bind all GUDHI classes to JS
EMSCRIPTEN_BINDINGS(gudhi) {
    class_<Simplex_tree<>>("SimplexTree")...
    class_<Alpha_complex<>>("AlphaComplex")...
    class_<Persistence<>>("Persistence")...
}
```

**Pros**: API matches native GUDHI exactly
**Cons**:
- Extremely complex
- Memory management nightmare
- Doesn't work with GUDHI's template-heavy code
- JavaScript developers unfamiliar with C++ concepts

### Option 2: Stateful WASM Module (Rejected)
```cpp
// Module holds state between calls
class GudhiModule {
    SimplexTree current_tree_;
public:
    void buildAlpha(...);  // Modifies current_tree_
    void computePersistence(...);  // Uses current_tree_
};
```

**Pros**: More like native API
**Cons**:
- Doesn't work with JavaScript's async nature
- Who owns the data?
- Hard to use with multiple datasets
- Confusing lifecycle

### Option 3: Current Approach - Functional/Data-Oriented (CHOSEN)
```cpp
// Pure functions: data in → data out
vector<SimplexData> computeAlpha(vector<double> coords);
vector<PersistencePair> computePersistence(vector<SimplexData> simplices);
```

**Pros**:
- ✅ Clean, predictable API
- ✅ Works perfectly with JavaScript
- ✅ No memory management issues
- ✅ Composable (functional style)
- ✅ Easy to test
- ✅ TypeScript-friendly

**Cons**:
- ⚠️ 20-40% performance overhead
- ⚠️ Different from native GUDHI API
- ⚠️ Can't directly expose all GUDHI features

---

## Current Implementation Pattern

### C++ Side

```cpp
// Define plain data structures
struct SimplexData { vector<int> vertices; double filtration; };
struct PersistencePair { int dim; double birth; double death; };

// Functional API
vector<SimplexData> computeAlpha(vector<double> coords) {
    // 1. Convert input to GUDHI types
    // 2. Create GUDHI objects internally
    // 3. Compute using GUDHI
    // 4. Extract results to plain data
    // 5. Return (objects destroyed)
}

// Emscripten bindings
EMSCRIPTEN_BINDINGS(persistent_cohomology) {
    register_vector<int>("VectorInt");
    register_vector<double>("VectorDouble");

    value_object<SimplexData>("SimplexData")
        .field("vertices", &SimplexData::vertices)
        .field("filtration", &SimplexData::filtration);

    function("computeAlpha", &computeAlpha);
}
```

### TypeScript Side

```typescript
// Import WASM module
import createModule from '../dist/persistent_cohomology.mjs';

// Wrapper class for ergonomics
export class GudhiPersistentCohomology {
  private module: Module;

  // High-level method
  computeAlphaComplexPersistence(points: Point3D[]) {
    // 1. Convert JS objects to flat array
    const coords = points.flatMap(p => [p.x, p.y, p.z, p.weight]);

    // 2. Call WASM (creates VectorDouble, calls C++, returns VectorSimplexData)
    const simplices = this.module.computeAlpha(coords);

    // 3. Call WASM again for persistence
    const pairs = this.module.computePersistence(simplices);

    // 4. Return as JS objects
    return {
      complex: this.convertSimplices(simplices),
      persistence: this.convertPairs(pairs)
    };
  }
}
```

---

## Future Improvements

### 1. Hybrid Approach
For very large datasets, could expose some GUDHI objects with careful memory management:

```cpp
// Handle-based API
class SimplexTreeHandle {
    std::shared_ptr<SimplexTree> tree_;
public:
    SimplexTreeHandle() : tree_(std::make_shared<SimplexTree>()) {}
    void insert(vector<int> vertices, double filtration) {
        tree_->insert_simplex_and_subfaces(vertices, filtration);
    }
};
```

### 2. Streaming API
For progressive computation:

```cpp
struct StreamingComputation {
    size_t total_work;
    size_t completed;

    bool step(size_t batch_size);
    vector<SimplexData> get_partial_results();
};
```

### 3. Zero-Copy Views (Advanced)
Use Emscripten heap views:

```typescript
// Access WASM memory directly
const heapView = new Float64Array(
  module.HEAPF64.buffer,
  pointer,
  length
);
```

---

## Summary: Key Differences

| Aspect | Native GUDHI | GUDHI-WASM |
|--------|-------------|------------|
| **API Style** | Object-oriented | Functional |
| **Data Transfer** | References | Serialization |
| **Object Lifetime** | Persistent | Per-call |
| **Memory Model** | Shared references | Copy on boundary |
| **State Management** | Stateful objects | Stateless functions |
| **Performance** | Optimal (zero-copy) | ~20-40% overhead |
| **Ease of Use** | C++ paradigms | JavaScript-friendly |
| **Type Safety** | C++ templates | TypeScript types |

**Bottom Line**: GUDHI-WASM trades some performance for:
- Clean JavaScript integration
- Type safety across boundaries
- Predictable memory management
- Functional programming style
