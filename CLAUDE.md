# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

GUDHI-WASM-Alpha compiles GUDHI's C++ weighted alpha complex functionality into WebAssembly using Emscripten. This enables topological data analysis (TDA) in the browser with performance approaching native C++. The project provides a TypeScript wrapper for type-safe usage.

**Key Technologies:**
- C++ (GUDHI library with CGAL dependencies)
- Emscripten for WebAssembly compilation
- TypeScript wrapper with strict type checking
- ESM module system (Node.js 18+)

## Build System

### Prerequisites
```bash
# Emscripten SDK must be installed and activated
source /path/to/emsdk_env.sh

# GUDHI and CGAL headers must be available
# Set GUDHI_INCLUDE_DIR and CGAL_INCLUDE_DIR if not in default paths
```

### Common Build Commands

```bash
# Build both TypeScript and WebAssembly (recommended)
npm run build

# Build only WebAssembly module
npm run build:wasm
# Or directly: chmod +x scripts/build.sh && scripts/build.sh

# Build only TypeScript
npm run build:ts

# Watch TypeScript changes during development
npm run dev

# Type checking without emitting files
npm run typecheck

# Clean all build artifacts and dependencies
npm run clean
```

### Build Configuration

The build script (`scripts/build.sh`) supports environment variables:
- `BUILD_MODE`: `release` (default), `debug`, or `size`
- `CXX_STANDARD`: `c++20` (default)
- `GUDHI_INCLUDE_DIR`: Path to GUDHI headers
- `CGAL_INCLUDE_DIR`: Path to CGAL headers
- `EIGEN_INCLUDE_DIR`: Path to Eigen3 headers (auto-detected if not set)

Example:
```bash
BUILD_MODE=debug scripts/build.sh
```

## Testing

```bash
# Run all tests
npm test

# Run specific test suites
npm run test:types    # Test type validation and conversion
npm run test:wrapper  # Test TypeScript wrapper
```

Tests use Node.js built-in test runner (Node 18+). Test files are in `test/` directory.

## Architecture

### Layer Structure

1. **C++ Core** (`src/alpha_wasm.cpp`)
   - Uses CGAL `Epick_d` kernel (inexact predicates) to avoid MPFR/GMP dependencies
   - Computes weighted alpha complexes via GUDHI's `Alpha_complex` class
   - Uses `Simplex_tree` for filtration extraction
   - Emscripten bindings expose C++ functions to JavaScript via `embind`
   - **Important:** Uses inexact kernel for WebAssembly compatibility; for production with exact predicates, switch to `Epeck_d` and link MPFR/GMP

2. **TypeScript Wrapper** (`src/index.ts`, `src/types.ts`)
   - `GudhiAlphaComplex` class: Main interface with initialization and computation methods
   - Input validation before calling WASM (coordinate format, weight validation)
   - Convenience functions: `computeAlphaComplex()`, `computeAlphaComplexFromCoords()`
   - Memory management: Properly deletes Emscripten vectors after use
   - Type-safe error handling with error codes: `INVALID_INPUT`, `INVALID_DIMENSIONS`, `INVALID_WEIGHTS`, `COMPUTATION_FAILED`

3. **Generated WASM** (`dist/alpha_wasm.mjs`, `dist/alpha_wasm.wasm`)
   - ES6 module output (`EXPORT_ES6=1`, `MODULARIZE=1`)
   - Works in browser, worker, and Node.js environments
   - Memory growth enabled for large datasets (`ALLOW_MEMORY_GROWTH=1`)

### Data Flow

**Input:** JavaScript Array of `Point3D` objects `{x, y, z, weight}` OR flat `number[]` array `[x0, y0, z0, w0, x1, y1, z1, w1, ...]`

**Processing:**
1. TypeScript validates input format and constraints
2. Converts to flat coordinate array if needed
3. Creates Emscripten `VectorDouble` and copies data
4. Calls WASM `computeWeightedAlphaComplex3D()`
5. C++ builds CGAL weighted points, constructs alpha complex, extracts simplices
6. Returns Emscripten `VectorSimplexData`
7. TypeScript converts to JavaScript `Simplex[]` array and analyzes results
8. Memory cleanup: Deletes Emscripten vectors

**Output:** `AlphaComplexResult` with simplices, vertex count, dimension, and dimension counts

### Key Types

```typescript
Point3D: { x: number, y: number, z: number, weight: number }
Simplex: { vertices: number[], filtration: number }
AlphaComplexResult: { simplices: Simplex[], vertices: number, dimension: number, dimensionCounts: Record<number, number> }

// Zigzag Persistence Types
ZigzagOperation: { op_type: 0|1, cell_id: number, boundary: number[], dimension: number, filtration: number }
ZigzagBar: { dimension: number, birth_index: number, death_index: number }
FilteredZigzagBar: { dimension: number, birth_value: number, death_value: number }
```

### Zigzag Persistence

Zigzag persistence extends standard persistent homology by allowing both insertions AND removals of simplices. This enables tracking topological features in time-varying data.

**Usage:**
```typescript
import { GudhiPersistentCohomology, createInsertOp, createRemoveOp } from 'gudhi-wasm';

const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

// Build operations sequence
const ops = [
  createInsertOp(0, [], 0, 0.0),       // Insert vertex 0
  createInsertOp(1, [], 0, 0.1),       // Insert vertex 1
  createInsertOp(2, [0, 1], 1, 0.2),   // Insert edge {0,1}
  createRemoveOp(2, 0.3),              // Remove edge
];

// Index-based result
const result = gudhi.computeZigzagPersistence(ops);
// result.bars: [{ dimension: 0, birth_index: 1, death_index: 2 }, ...]

// Filtration-based result
const filtered = gudhi.computeFilteredZigzagPersistence(ops);
// filtered.bars: [{ dimension: 0, birth_value: 0.1, death_value: 0.2 }, ...]
```

**Validation:** Tests compare against GUDHI C++ documentation examples (see `test/zigzag_ground_truth.test.mjs`).

## Important Implementation Details

### CGAL Kernel Choice
The C++ code uses `CGAL::Epick_d` (inexact kernel) to avoid GMP/MPFR dependencies in WebAssembly. This is suitable for most applications but may have numerical precision issues for degenerate cases. For production with exact predicates, switch to `CGAL::Epeck_d` and compile GMP/MPFR with Emscripten.

### Memory Management
The TypeScript wrapper manually manages Emscripten vector memory. When modifying code that interacts with WASM:
- Always call `.delete()` on Emscripten vectors after use
- Create vectors, use them, delete them in the same function scope
- See `src/index.ts:83-111` for the pattern

### Coordinate Format
All 3D points with weights use a flat array format: `[x, y, z, weight, x, y, z, weight, ...]`
- Length must be multiple of 4
- Weights must be non-negative (enforced in both TypeScript and C++)
- All values must be finite numbers

### Build Dependencies
The build requires header-only access to:
- GUDHI (computational topology library)
- CGAL (computational geometry library)
- Eigen3 (linear algebra, auto-detected)

No linking required; all compiled into standalone WASM module.

## Development Workflow

### Making Changes to C++ Code
1. Edit `src/alpha_wasm.cpp`
2. Run `npm run build:wasm` to recompile
3. Test with `npm test` or manual testing via examples
4. If adding/changing bindings, update TypeScript types in `src/types.ts`

### Making Changes to TypeScript Wrapper
1. Edit files in `src/`
2. Run `npm run dev` for watch mode OR `npm run build:ts` for single build
3. Run `npm run typecheck` to verify no type errors
4. Test with `npm test`

### Testing Changes
Use the examples to verify functionality:
```bash
# Node.js example
node examples/node/example.mjs

# Browser example (requires built dist/ files)
npm run demo:wasm
# Then open http://localhost:8000/examples/web/index.html
```

### Debugging
- **C++ issues:** Build with `BUILD_MODE=debug` for debug symbols and `-g` flag
- **TypeScript issues:** Check `npm run typecheck` output
- **WASM loading issues:** Check browser console for module initialization errors
- **Computation errors:** Enable Emscripten assertions (already enabled via `ASSERTIONS=1`)

## Project Structure Notes

- `src/`: Source code (TypeScript wrapper + C++ WASM implementation)
- `dist/`: Build outputs (created by build scripts, gitignored)
- `examples/`: Basic usage examples (Node.js and browser)
- `demos/`: Comprehensive demonstrations (Python, TypeScript, browser comparison)
- `test/`: Test files using Node.js test runner
- `scripts/`: Build scripts (mainly `build.sh` for Emscripten compilation)
- `alpha-complex-demo/`: Separate React/Vite demo application with its own package.json

## Common Issues

### Emscripten Not Found
```
Error: em++ not found in PATH
Solution: source /path/to/emsdk_env.sh
```

### CGAL/GUDHI Headers Not Found
```
Error: CGAL headers not found at: /path/to/include/CGAL
Solution: Install CGAL/GUDHI or set CGAL_INCLUDE_DIR/GUDHI_INCLUDE_DIR environment variables
```

### Import Path Errors
The TypeScript wrapper imports from `../dist/alpha_wasm.mjs` (one level up from `src/`). If you move files, update import paths accordingly.

### WASM Module Initialization
The module must be initialized before use:
```typescript
const alphaComplex = new GudhiAlphaComplex();
await alphaComplex.initialize();  // Required!
```

### Weight Validation
Weights must be non-negative. This is validated in both TypeScript (pre-flight) and C++ (safety check). Negative weights will throw `ValidationError` with code `INVALID_WEIGHTS`.
