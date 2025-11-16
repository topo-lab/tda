# GUDHI‑WASM‑Alpha

This project compiles GUDHI’s C++ weighted alpha complex module into WebAssembly using Emscripten.
It enables topological computations (alpha complex construction, simplex tree generation, filtration extraction)
in the browser. The output integrates with JavaScript frameworks like React and Three.js for 3D visualization.

## Project Overview

This repository is dedicated to compiling GUDHI’s C++ **weighted alpha complex** functionality into **WebAssembly** using **Emscripten**, making powerful topological data analysis (TDA) tools accessible via the web.

### What You’ll Find Here

- **GUDHI Computation in the Browser**
  We extract the core logic of GUDHI’s `Alpha_complex` (including its weighted variant) and compile it into a WebAssembly module, enabling calculations to run efficiently in a web environment. GUDHI constructs simplicial complexes (e.g., alpha complexes) using CGAL regular triangulations, providing filtration values and simplex data structures like `Simplex_tree` ([gudhi.inria.fr][1]).

- **Emscripten Toolchain Integration**
  We leverage Emscripten — a robust LLVM-to-WebAssembly compiler — to cross-compile the C++ code into `.wasm` modules, ready for web and Node.js usage ([emscripten.org][2], [GitHub][3]).

- **JavaScript Bindings & Demo Integration**
  The repository includes wrapper code (via Embind or `extern "C"` APIs) to expose GUDHI computations to JavaScript, suitable for use in frameworks like React or Three.js. This enables interactive 3D visualizations of alpha complexes directly in the browser.

### Why This Repo Matters

- **Bridging High-Performance TDA to Web**
  Makes advanced topology algorithms—typically available only in native C++ tools—usable in accessible web apps.

- **Reusable Foundation**
  Provides boilerplate for binding C++ libraries (especially CGAL/GUDHI) via WebAssembly, easing future TDA or geometry tool integrations.

- **Open Source Value**
  Serves the community by lowering the barrier to browser-based computational geometry and TDA. Future expansions (e.g., Rips complexes, persistent homology, WebGPU visualization) can build on this foundation.

---

### Suggested Repository Title Options

- `gudhi-wasm-alpha`
- `gudhi-emscripten-wasm`
- `gudhi-wasm-visualizer`

Each name clearly signals the inclusion of GUDHI, WebAssembly, and alpha complex support.

---

### Example README Intro

```
# GUDHI‑WASM‑Alpha

This project compiles GUDHI’s C++ weighted alpha complex module into WebAssembly using Emscripten.
It enables topological computations (alpha complex construction, simplex tree generation, filtration extraction)
in the browser. The output integrates with JavaScript frameworks like React and Three.js for 3D visualization.
```

---

[1]: https://gudhi.inria.fr/doc/3.5.0/group__alpha__complex.html?utm_source=chatgpt.com "Alpha complex"
[2]: https://emscripten.org/docs/compiling/WebAssembly.html?utm_source=chatgpt.com "Building to WebAssembly"
[3]: https://github.com/emscripten-core/emscripten?utm_source=chatgpt.com "Emscripten: An LLVM-to-WebAssembly Compiler"


## Build

Prereqs:
- Emscripten SDK installed and activated (source emsdk_env.sh)
- GUDHI and CGAL headers available (set GUDHI_INCLUDE_DIR and CGAL_INCLUDE_DIR if not in default paths)

Build:
```bash
chmod +x scripts/build.sh
scripts/build.sh
```
Outputs: `dist/alpha_wasm.mjs` and `dist/alpha_wasm.wasm`.

## Demos

This repository includes five comprehensive demos showing different ways to use GUDHI's alpha complex functionality:

### 1. Python Demo (Native GUDHI)

**File:** `demos/python_alpha_demo.py`

The Python demo uses the native GUDHI library to compute weighted alpha complexes and provides detailed analysis and visualization.

**Prerequisites:**
```bash
pip install -r demos/requirements.txt
```

**Run:**
```bash
python3 demos/python_alpha_demo.py
```

**Features:**
- Creates sample 3D points with weights (circle topology)
- Computes weighted alpha complex using native GUDHI
- Analyzes simplices by dimension
- Generates 3D visualization of input points
- Shows filtration value analysis

### 2. Filtration Animation (Educational Demo) ⭐ NEW!

**File:** `demos/filtration_animation_demo.html`

Interactive animation showing how the alpha complex is built progressively as you increase the filtration radius. Perfect for understanding how simplices "appear" at critical radii!

**Run:**
```bash
# Start local server from repository root
python3 -m http.server 8000
# Open: http://localhost:8000/demos/filtration_animation_demo.html
```

**Features:**
- 🎬 **Animated filtration**: Watch simplices appear as radius increases
- 🎚️ **Interactive slider**: Control the filtration value manually
- ▶️ **Auto-play mode**: Automatic animation through the entire filtration
- ⏭️ **Step-through**: Jump to the next critical radius
- 📊 **Live statistics**: Real-time counts of active simplices by dimension
- 🕐 **Timeline**: See all critical radii where simplices are born
- 🎨 **3D visualization**: Points, edges, and triangles rendered in real-time
- 🎓 **Educational**: Perfect for learning how alpha complexes work!

### 3. Alpha Complex Visualization (Interactive Plotly Demo)

**File:** `demos/alpha_complex_visualization.html`

Interactive 3D visualization demo using Plotly to display alpha complex computation on circle and sphere samples.

**Run:**
```bash
# Start local server
python3 -m http.server 8000
# Open: http://localhost:8000/demos/alpha_complex_visualization.html
```

**Features:**
- Real-time WebAssembly computation with Plotly 3D visualization
- Choose between circle, sphere, or both geometries
- Adjustable parameters: number of points, radius, weights
- Interactive 3D plots showing points and edges
- Detailed statistics: simplex counts by dimension
- Beautiful gradient UI with responsive design

### 4. WebAssembly Demo

**File:** `demos/wasm_demo.html`

Interactive web demo that showcases real-time weighted alpha complex computation using WebAssembly in the browser.

**Run:**
```bash
# Start local server
python3 -m http.server 8000
# Open: http://localhost:8000/demos/wasm_demo.html
```

**Features:**
- Real-time WebAssembly computation in browser
- Performance metrics showing execution time
- Interactive chart showing simplex distribution by dimension
- Comprehensive result analysis with detailed simplex information
- No server round-trip required - all computation happens client-side

### 5. TypeScript Wrapper Demo

**File:** `demos/ts_wrapper_demo.ts`

Demonstrates the TypeScript wrapper interface for the WebAssembly module with proper type safety and error handling.

**Prerequisites:**
```bash
npm install
```

**Run:**
```bash
npm run demo:ts
```

**Features:**
- TypeScript class-based interface
- Comprehensive input validation
- Multiple usage patterns (class, convenience functions)
- Error handling with detailed error codes
- Performance timing and result analysis

## Usage Examples

### Node.js (ESM)
```bash
node examples/node/example.mjs
```

### Browser (Web)
```bash
# Serve the repository
python3 -m http.server 8000
# Open: http://localhost:8000/examples/web/index.html
```

### TypeScript/JavaScript API

#### Basic Usage (Raw WASM)
```javascript
import createModule from './dist/alpha_wasm.mjs';

// Initialize module
const Module = await createModule();

// Prepare coordinates [x, y, z, weight, ...]
const coords = [1, -1, -1, 4.0, -1, 1, -1, 4.0];

// Compute alpha complex
const simplices = Module.computeWeightedAlphaComplex3D(coords);
console.log(`Found ${simplices.length} simplices`);
```

#### TypeScript Wrapper (Recommended)
```typescript
import { GudhiAlphaComplex, Point3D } from './src/index.js';

// Initialize wrapper
const alphaComplex = new GudhiAlphaComplex();
await alphaComplex.initialize();

// Define points with type safety
const points: Point3D[] = [
  { x: 1, y: -1, z: -1, weight: 4.0 },
  { x: -1, y: 1, z: -1, weight: 4.0 },
];

// Compute with full type safety
const result = alphaComplex.computeWeightedAlphaComplex(points);
console.log(`Vertices: ${result.vertices}, Simplices: ${result.simplices.length}`);
```

#### Convenience Functions
```typescript
import { computeAlphaComplex, computeAlphaComplexFromCoords } from './src/index.js';

// From Point3D array
const result1 = await computeAlphaComplex(points);

// From flat coordinates
const coords = [1, -1, -1, 4.0, -1, 1, -1, 4.0];
const result2 = await computeAlphaComplexFromCoords(coords);
```

## API Reference

### Core Types
- `Point3D`: `{ x: number, y: number, z: number, weight: number }`
- `Simplex`: `{ vertices: number[], filtration: number }`
- `AlphaComplexResult`: `{ simplices: Simplex[], vertices: number, dimension: number, dimensionCounts: Record<number, number> }`

### Validation
```typescript
import { validateCoordinates } from './src/types.js';

try {
  validateCoordinates([1, 2, 3, 4]); // ✓ Valid
  validateCoordinates([1, 2, 3]);    // ✗ Throws ValidationError
} catch (error) {
  console.log(`Error code: ${error.code}`); // 'INVALID_DIMENSIONS'
}
```

## Development

### Building
```bash
# Build everything (TypeScript + WebAssembly)
npm run build

# Build only WebAssembly module
npm run build:wasm

# Watch TypeScript changes
npm run dev
```

### Project Structure
```
gudhi-wasm-alpha/
├── src/
│   ├── alpha_wasm.cpp      # C++ WebAssembly wrapper
│   ├── types.ts           # TypeScript type definitions
│   └── index.ts           # Main TypeScript wrapper
├── dist/                  # Built outputs
├── examples/              # Basic usage examples
├── demos/                 # Comprehensive demos
└── scripts/               # Build scripts
```

## Technical Notes

- **Kernel:** Uses CGAL `Epick_d` (inexact) to avoid MPFR/GMP dependencies in WebAssembly
- **Performance:** WebAssembly provides near-native performance for computational geometry
- **Browser Support:** Modern browsers with WebAssembly support (Chrome 57+, Firefox 52+, Safari 11+)
- **Memory:** Uses `ALLOW_MEMORY_GROWTH` for handling large datasets
- **Error Handling:** Comprehensive validation and error reporting

For production use with exact predicates, consider switching to `Epeck_d` kernel and linking MPFR/GMP built with Emscripten.

## License

MIT License - see LICENSE file for details.

---

*This project demonstrates the power of WebAssembly for bringing high-performance computational geometry algorithms to the web platform.*


