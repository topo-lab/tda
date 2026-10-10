/**
 * Performance benchmark suite for tda-wasm.
 * Measures WebAssembly performance; results comparable with benchmark_native.py
 * (native Python GUDHI) via compare_results.py.
 *
 * Methodology: each measurement runs WARMUP unmeasured iterations, then RUNS
 * measured iterations; duration_ms is the median wall-clock time.
 *
 * Usage: node benchmarks/benchmark_wasm.mjs
 * Output: benchmarks/benchmark_results_wasm.json
 */

import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';
// Builders return typed arrays ({ vertices, offsets, filtrations }); persistence
// returns a Float64Array [dimension, birth, death] * m.
import { performance } from 'node:perf_hooks';
import { writeFileSync, readFileSync } from 'node:fs';
import os from 'node:os';

const WARMUP = 2;
const RUNS = 5;

/** Toolchain record written by scripts/build_ph.sh next to the .wasm. */
function readBuildInfo() {
  try {
    return JSON.parse(
      readFileSync(new URL('../dist/build_info.json', import.meta.url), 'utf8')
    );
  } catch {
    return null;
  }
}

function median(values) {
  const sorted = [...values].sort((a, b) => a - b);
  const mid = Math.floor(sorted.length / 2);
  return sorted.length % 2 === 0 ? (sorted[mid - 1] + sorted[mid]) / 2 : sorted[mid];
}

/**
 * Run fn WARMUP times unmeasured, then RUNS times measured.
 * Returns { duration_ms (median), min_ms, runs, result (last return value) }.
 */
function timeMedian(fn, { warmup = WARMUP, runs = RUNS } = {}) {
  let result;
  for (let i = 0; i < warmup; i++) {
    result = fn();
  }
  const times = [];
  for (let i = 0; i < runs; i++) {
    const start = performance.now();
    result = fn();
    times.push(performance.now() - start);
  }
  return {
    duration_ms: median(times),
    min_ms: Math.min(...times),
    runs,
    result
  };
}

/** Deterministic LCG, seed 42, matching the original benchmark. */
function makeRandom() {
  let seed = 42;
  return () => {
    seed = (seed * 9301 + 49297) % 233280;
    return seed / 233280;
  };
}

class WasmBenchmark {
  constructor() {
    this.results = {
      metadata: {
        package: 'tda-wasm',
        date: new Date().toISOString(),
        node: process.version,
        cpu: os.cpus()[0]?.model ?? 'unknown',
        platform: `${os.platform()} ${os.release()}`,
        warmup: WARMUP,
        runs: RUNS,
        build: readBuildInfo(),
        note: 'duration_ms is the median of measured runs'
      },
      rips_complex: [],
      alpha_complex: [],
      cubical_complex: [],
      persistence: [],
      rips_end_to_end: [],
      bottleneck: [],
      wasserstein: [],
      betti_curve: [],
      persistence_landscape: [],
      persistence_image: []
    };
    this.gudhi = null;
  }

  async initialize() {
    this.gudhi = new GudhiPersistentCohomology();
    await this.gudhi.initialize();
  }

  generatePoints2D(n) {
    const random = makeRandom();
    const points = [];
    for (let i = 0; i < n; i++) {
      points.push(random(), random());
    }
    return points;
  }

  generateWeightedPoints3D(n) {
    const random = makeRandom();
    const points = [];
    for (let i = 0; i < n; i++) {
      points.push({ x: random(), y: random(), z: random(), weight: 0 });
    }
    return points;
  }

  generateImage2D(size) {
    const random = makeRandom();
    const data = [];
    for (let i = 0; i < size * size; i++) {
      data.push(random());
    }
    return data;
  }

  generateDiagramPair(nPairs) {
    const random = makeRandom();
    const diag1 = [];
    const diag2 = [];
    for (let i = 0; i < nPairs; i++) {
      const death1 = random() * 0.5 + 0.5;
      diag1.push({ dimension: 0, birth: 0, death: death1 });
      diag2.push({ dimension: 0, birth: 0, death: death1 + random() * 0.1 - 0.05 });
    }
    return [diag1, diag2];
  }

  generateDiagram(nPairs) {
    const random = makeRandom();
    const diagram = [];
    for (let i = 0; i < nPairs; i++) {
      const birth = random();
      const death = birth + random() * 0.5;
      diagram.push({ dimension: 1, birth, death });
    }
    return diagram;
  }

  benchmarkRipsComplex(nPoints, maxEdgeLength = 2.0) {
    const points = this.generatePoints2D(nPoints);
    const t = timeMedian(() => this.gudhi.computeRipsComplex(points, 2, maxEdgeLength, 2));
    return {
      n_points: nPoints,
      n_simplices: t.result.filtrations.length,
      duration_ms: t.duration_ms,
      min_ms: t.min_ms,
      runs: t.runs,
      throughput_points_per_sec: (nPoints / t.duration_ms) * 1000
    };
  }

  benchmarkAlphaComplex(nPoints) {
    const points = this.generateWeightedPoints3D(nPoints);
    const t = timeMedian(() => this.gudhi.computeWeightedAlphaComplex(points));
    return {
      n_points: nPoints,
      n_simplices: t.result.filtrations.length,
      duration_ms: t.duration_ms,
      min_ms: t.min_ms,
      runs: t.runs,
      throughput_points_per_sec: (nPoints / t.duration_ms) * 1000
    };
  }

  benchmarkCubicalComplex(imageSize) {
    const image = this.generateImage2D(imageSize);
    const t = timeMedian(() => this.gudhi.computeCubicalComplex2D(image, imageSize, imageSize));
    const nCells = imageSize * imageSize;
    return {
      image_size: `${imageSize}x${imageSize}`,
      n_cells: nCells,
      duration_ms: t.duration_ms,
      min_ms: t.min_ms,
      runs: t.runs,
      throughput_cells_per_sec: (nCells / t.duration_ms) * 1000
    };
  }

  benchmarkPersistence(nPoints) {
    const points = this.generatePoints2D(nPoints);
    const complex = this.gudhi.computeRipsComplex(points, 2, 2.0, 2);
    const t = timeMedian(() => this.gudhi.computePersistence(complex));
    return {
      n_points: nPoints,
      n_simplices: complex.filtrations.length,
      n_pairs: t.result.length / 3,
      duration_ms: t.duration_ms,
      min_ms: t.min_ms,
      runs: t.runs
    };
  }

  benchmarkRipsEndToEnd(nPoints, maxEdgeLength = 2.0) {
    // Point cloud -> persistence diagram, everything inside the timer.
    // Cross-package task shared with benchmark_native.py / benchmark_ripser.py.
    const points = this.generatePoints2D(nPoints);
    const t = timeMedian(() => {
      const complex = this.gudhi.computeRipsComplex(points, 2, maxEdgeLength, 2);
      return this.gudhi.computePersistence(complex);
    });
    return {
      n_points: nPoints,
      n_pairs: t.result.length / 3,
      duration_ms: t.duration_ms,
      min_ms: t.min_ms,
      runs: t.runs
    };
  }

  benchmarkBottleneck(nPairs) {
    const [diag1, diag2] = this.generateDiagramPair(nPairs);
    const t = timeMedian(() => this.gudhi.computeBottleneckDistance(diag1, diag2));
    return {
      n_pairs: nPairs,
      distance: t.result,
      duration_ms: t.duration_ms,
      min_ms: t.min_ms,
      runs: t.runs
    };
  }

  benchmarkWasserstein(nPairs, q = 2) {
    const [diag1, diag2] = this.generateDiagramPair(nPairs);
    const t = timeMedian(() => this.gudhi.computeWassersteinDistance(diag1, diag2, q));
    return {
      n_pairs: nPairs,
      q,
      distance: t.result,
      duration_ms: t.duration_ms,
      min_ms: t.min_ms,
      runs: t.runs
    };
  }

  benchmarkBettiCurve(nPoints) {
    const points = this.generatePoints2D(nPoints);
    const complex = this.gudhi.computeRipsComplex(points, 2, 2.0, 2);
    const filtrationValues = [0, 0.5, 1.0, 1.5, 2.0];
    const t = timeMedian(() => this.gudhi.computeBettiCurve(complex, filtrationValues));
    return {
      n_points: nPoints,
      n_filtration_values: filtrationValues.length,
      duration_ms: t.duration_ms,
      min_ms: t.min_ms,
      runs: t.runs
    };
  }

  benchmarkPersistenceLandscape(nPairs) {
    const diagram = this.generateDiagram(nPairs);
    const evaluationPoints = Array.from({ length: 100 }, (_, i) => i * 0.01);
    const t = timeMedian(() => this.gudhi.computePersistenceLandscape(diagram, 1, evaluationPoints));
    return {
      n_pairs: nPairs,
      n_eval_points: evaluationPoints.length,
      duration_ms: t.duration_ms,
      min_ms: t.min_ms,
      runs: t.runs
    };
  }

  benchmarkPersistenceImage(nPairs) {
    const diagram = this.generateDiagram(nPairs);
    const t = timeMedian(() => this.gudhi.computePersistenceImage(diagram, [20, 20], 'auto', 0.1));
    return {
      n_pairs: nPairs,
      resolution: '20x20',
      duration_ms: t.duration_ms,
      min_ms: t.min_ms,
      runs: t.runs,
      image_pixels: t.result.image.length
    };
  }

  async runAllBenchmarks() {
    console.log('='.repeat(70));
    console.log('tda-wasm Performance Benchmark');
    console.log(`Node ${process.version} | warmup=${WARMUP}, runs=${RUNS}, reporting median`);
    console.log('='.repeat(70));

    // Rips Complex. Note: maxEdgeLength=2.0 over unit-square points connects
    // every pair, so the 2-skeleton is complete: C(n,2) edges + C(n,3)
    // triangles. n=500 would be ~20.7M triangles; capped at 200.
    console.log('\n1. Rips Complex Construction');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200]) {
      const result = this.benchmarkRipsComplex(n);
      this.results.rips_complex.push(result);
      console.log(`  ${String(n).padStart(4)} points: ${result.duration_ms.toFixed(2).padStart(8)} ms | ` +
                  `${String(result.n_simplices).padStart(7)} simplices | ` +
                  `${result.throughput_points_per_sec.toFixed(0).padStart(8)} pts/sec`);
    }

    // Alpha Complex (3D weighted points, weight=0)
    console.log('\n2. Weighted Alpha Complex (3D)');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200, 500]) {
      const result = this.benchmarkAlphaComplex(n);
      this.results.alpha_complex.push(result);
      console.log(`  ${String(n).padStart(4)} points: ${result.duration_ms.toFixed(2).padStart(8)} ms | ` +
                  `${String(result.n_simplices).padStart(7)} simplices | ` +
                  `${result.throughput_points_per_sec.toFixed(0).padStart(8)} pts/sec`);
    }

    // Cubical Complex
    console.log('\n3. Cubical Complex (2D Images)');
    console.log('-'.repeat(70));
    for (const size of [10, 20, 50, 100]) {
      const result = this.benchmarkCubicalComplex(size);
      this.results.cubical_complex.push(result);
      console.log(`  ${result.image_size.padStart(8)}: ${result.duration_ms.toFixed(2).padStart(8)} ms | ` +
                  `${String(result.n_cells).padStart(6)} cells | ` +
                  `${result.throughput_cells_per_sec.toFixed(0).padStart(10)} cells/sec`);
    }

    // Persistence Computation (complex construction excluded from timing)
    console.log('\n4. Persistent Homology Computation');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200]) {
      const result = this.benchmarkPersistence(n);
      this.results.persistence.push(result);
      console.log(`  ${String(n).padStart(4)} points: ${result.duration_ms.toFixed(2).padStart(8)} ms | ` +
                  `${String(result.n_simplices).padStart(7)} simplices | ` +
                  `${String(result.n_pairs).padStart(4)} pairs`);
    }

    // Rips end-to-end (cross-package task: also run by benchmark_native.py
    // and benchmark_ripser.py on identical datasets)
    console.log('\n4b. Rips End-to-End (points -> diagram)');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200]) {
      const result = this.benchmarkRipsEndToEnd(n);
      this.results.rips_end_to_end.push(result);
      console.log(`  ${String(n).padStart(4)} points: ${result.duration_ms.toFixed(2).padStart(8)} ms | ` +
                  `${String(result.n_pairs).padStart(4)} pairs`);
    }

    // Bottleneck Distance
    console.log('\n5. Bottleneck Distance');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200, 500]) {
      const result = this.benchmarkBottleneck(n);
      this.results.bottleneck.push(result);
      console.log(`  ${String(n).padStart(4)} pairs: ${result.duration_ms.toFixed(2).padStart(8)} ms | ` +
                  `distance = ${result.distance.toFixed(6)}`);
    }

    // Wasserstein Distance. Exact since 2026-10-05 (network simplex of the
    // Rust core; Hera's auction at a 0.01 relative error before), as is
    // Python GUDHI's (POT's exact optimal transport).
    console.log('\n6. Wasserstein Distance (q=2, exact)');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200, 500]) {
      const result = this.benchmarkWasserstein(n, 2);
      this.results.wasserstein.push(result);
      console.log(`  ${String(n).padStart(4)} pairs: ${result.duration_ms.toFixed(2).padStart(8)} ms | ` +
                  `distance = ${result.distance.toFixed(6)}`);
    }

    // Betti Curve
    console.log('\n7. Betti Curve (5 filtration values)');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200]) {
      const result = this.benchmarkBettiCurve(n);
      this.results.betti_curve.push(result);
      console.log(`  ${String(n).padStart(4)} points: ${result.duration_ms.toFixed(2).padStart(8)} ms`);
    }

    // Persistence Landscape
    console.log('\n8. Persistence Landscape (100 eval points)');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200, 500]) {
      const result = this.benchmarkPersistenceLandscape(n);
      this.results.persistence_landscape.push(result);
      console.log(`  ${String(n).padStart(4)} pairs: ${result.duration_ms.toFixed(2).padStart(8)} ms`);
    }

    // Persistence Image
    console.log('\n9. Persistence Image (20x20)');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200, 500]) {
      const result = this.benchmarkPersistenceImage(n);
      this.results.persistence_image.push(result);
      console.log(`  ${String(n).padStart(4)} pairs: ${result.duration_ms.toFixed(2).padStart(8)} ms`);
    }

    console.log('\n' + '='.repeat(70));

    writeFileSync(new URL('./benchmark_results_wasm.json', import.meta.url),
                  JSON.stringify(this.results, null, 2));
    console.log('\nResults saved to: benchmarks/benchmark_results_wasm.json');

    return this.results;
  }

  dispose() {
    if (this.gudhi) {
      this.gudhi.dispose();
    }
  }
}

// Run benchmarks
(async () => {
  const benchmark = new WasmBenchmark();
  await benchmark.initialize();

  try {
    await benchmark.runAllBenchmarks();
  } finally {
    benchmark.dispose();
  }
})();
