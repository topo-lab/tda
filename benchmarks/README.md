# Performance Benchmarks

This directory contains performance benchmarks comparing GUDHI-WASM against native Python GUDHI.

## Benchmark Suite

The benchmark suite tests the following operations:

1. **Rips Complex Construction** - Point cloud to simplicial complex
2. **Cubical Complex Construction** - Image data to cubical complex
3. **Persistent Homology Computation** - Computing persistence pairs
4. **Bottleneck Distance** - Exact bottleneck distance between diagrams
5. **Wasserstein Distance** - q-Wasserstein distance (greedy approximation in WASM)
6. **Betti Curve** - Betti numbers across filtration values
7. **Persistence Landscape** - Landscape function computation
8. **Persistence Image** - Persistence diagram to 2D image

## Running Benchmarks

### Prerequisites

**Python (Native GUDHI):**
```bash
pip install gudhi numpy
```

**Node.js (WASM):**
```bash
npm install
npm run build
```

### Run Native Python Benchmark

```bash
python benchmarks/benchmark_native.py
```

Output: `benchmarks/benchmark_results_native.json`

### Run WASM Benchmark

```bash
node benchmarks/benchmark_wasm.mjs
```

Output: `benchmarks/benchmark_results_wasm.json`

### Compare Results

```bash
python benchmarks/compare_results.py
```

This generates a detailed comparison report including:
- Side-by-side timing comparisons
- Performance ratios (WASM vs Native)
- Executive summary
- Recommendations for use cases

## Benchmark Parameters

### Dataset Sizes

- **Rips Complex**: 10, 50, 100, 200, 500 points
- **Cubical Complex**: 10×10, 20×20, 50×50, 100×100 images
- **Persistence**: 10, 50, 100, 200 points
- **Bottleneck/Wasserstein**: 10, 50, 100, 200, 500 pairs
- **Betti Curve**: 10, 50, 100, 200, 500 points
- **Persistence Landscape**: 10, 50, 100, 200, 500 pairs (100 evaluation points)
- **Persistence Image**: 10, 50, 100, 200, 500 pairs (20×20 resolution)

### Configuration

- **Rips max edge length**: 2.0
- **Max simplex dimension**: 2 (triangles)
- **Coefficient field**: Z/2Z
- **Wasserstein q parameter**: 2
- **Image sigma**: 0.1
- **Random seed**: 42 (for reproducibility)

## Expected Results

### Typical Performance Ratios (WASM vs Native)

Based on preliminary testing:

- **Rips Complex**: ~2-3x slower
- **Cubical Complex**: ~1.5-2x slower
- **Persistence**: ~2-4x slower
- **Bottleneck Distance**: ~1.5-2x slower
- **Wasserstein Distance**: ~1-2x (note: different algorithms)
- **Betti Curve**: ~2-3x slower
- **Persistence Landscape**: ~1.5-2x slower
- **Persistence Image**: ~2-3x slower

*Note: Actual ratios depend on dataset characteristics and browser/Node.js version*

## Interpreting Results

### Performance Status Icons

- ✓ **Faster than native** - WASM is actually faster (rare)
- ≈ **Comparable** - Less than 2x slower (excellent for web)
- ⚠ **Acceptable** - 2-5x slower (good for moderate datasets)
- ✗ **Much slower** - More than 5x slower (consider optimization)

### When WASM Performance is Good

- **< 2x slower**: Excellent for web applications
- **2-3x slower**: Acceptable for interactive use
- **3-5x slower**: Usable for small-medium datasets
- **> 5x slower**: Consider native for production

## Optimization Opportunities

### Current Optimizations

- Release build with `-O3`
- Size optimization flags
- Efficient memory management
- Direct JavaScript array returns (no extra conversions)

### Potential Future Optimizations

1. **SIMD**: Vectorized operations for distance computations
2. **Threading**: WebWorkers for parallel processing
3. **Streaming**: Incremental processing for large datasets
4. **Caching**: Memoization for repeated computations
5. **Approximation**: Trade accuracy for speed where acceptable

## Limitations

### WASM Constraints

- **No exact arithmetic**: Uses `Epick_d` kernel (inexact predicates)
- **Single-threaded**: No multi-threading support currently
- **Memory growth**: Large datasets may hit browser limits
- **Startup overhead**: Module initialization time

### Algorithm Differences

- **Wasserstein**: WASM uses greedy matching (approximation) vs optimal transport (exact) in Python
- **Precision**: Floating-point differences may cause slight variations

## Continuous Integration

To automate benchmarking:

```bash
# Run both benchmarks and compare
npm run benchmark:all
```

This runs:
1. WASM benchmark
2. Native Python benchmark (if available)
3. Comparison script
4. Generates report

## Contributing

To add new benchmarks:

1. Add operation to `benchmark_native.py`
2. Add corresponding operation to `benchmark_wasm.mjs`
3. Use same random seed (42) for reproducibility
4. Update `compare_results.py` to include new operation
5. Document expected performance ratios

## References

- [GUDHI Documentation](https://gudhi.inria.fr/)
- [WebAssembly Performance](https://emscripten.org/docs/optimizing/Optimizing-Code.html)
- [V8 Benchmarking Best Practices](https://v8.dev/blog/benchmarking)
