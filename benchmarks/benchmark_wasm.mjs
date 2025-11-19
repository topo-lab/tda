/**
 * Performance Benchmark Suite for GUDHI-WASM
 * Measures WebAssembly performance for comparison with native Python GUDHI
 */

import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';
import { performance } from 'node:perf_hooks';
import { writeFileSync } from 'node:fs';

class WasmBenchmark {
  constructor() {
    this.results = {
      rips_complex: [],
      alpha_complex: [],
      cubical_complex: [],
      persistence: [],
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
    /**Generate n random 2D points (seeded for reproducibility)*/
    const points = [];
    let seed = 42;
    const random = () => {
      seed = (seed * 9301 + 49297) % 233280;
      return seed / 233280;
    };

    for (let i = 0; i < n; i++) {
      points.push(random(), random());
    }
    return points;
  }

  generatePoints3D(n) {
    /**Generate n random 3D points*/
    const points = [];
    let seed = 42;
    const random = () => {
      seed = (seed * 9301 + 49297) % 233280;
      return seed / 233280;
    };

    for (let i = 0; i < n; i++) {
      points.push(random(), random(), random());
    }
    return points;
  }

  generateImage2D(size) {
    /**Generate size x size random grayscale image*/
    const data = [];
    let seed = 42;
    const random = () => {
      seed = (seed * 9301 + 49297) % 233280;
      return seed / 233280;
    };

    for (let i = 0; i < size * size; i++) {
      data.push(random());
    }
    return data;
  }

  benchmarkRipsComplex(nPoints, maxEdgeLength = 2.0) {
    /**Benchmark Rips complex construction*/
    const points = this.generatePoints2D(nPoints);

    const start = performance.now();
    const complex = this.gudhi.computeRipsComplex(points, 2, maxEdgeLength, 2);
    const duration = performance.now() - start;

    return {
      n_points: nPoints,
      n_simplices: complex.simplices.length,
      duration_ms: duration,
      throughput_points_per_sec: (nPoints / duration) * 1000
    };
  }

  benchmarkCubicalComplex(imageSize) {
    /**Benchmark Cubical complex construction*/
    const image = this.generateImage2D(imageSize);

    const start = performance.now();
    const complex = this.gudhi.computeCubicalComplex2D(image, imageSize, imageSize);
    const duration = performance.now() - start;

    const nCells = imageSize * imageSize;

    return {
      image_size: `${imageSize}x${imageSize}`,
      n_cells: nCells,
      duration_ms: duration,
      throughput_cells_per_sec: (nCells / duration) * 1000
    };
  }

  benchmarkPersistence(nPoints) {
    /**Benchmark persistence computation*/
    const points = this.generatePoints2D(nPoints);
    const complex = this.gudhi.computeRipsComplex(points, 2, 2.0, 2);

    const start = performance.now();
    const persistence = this.gudhi.computePersistence(complex.simplices);
    const duration = performance.now() - start;

    return {
      n_points: nPoints,
      n_simplices: complex.simplices.length,
      n_pairs: persistence.pairs.length,
      duration_ms: duration
    };
  }

  benchmarkBottleneck(nPairs) {
    /**Benchmark bottleneck distance computation*/
    // Generate two similar diagrams
    let seed = 42;
    const random = () => {
      seed = (seed * 9301 + 49297) % 233280;
      return seed / 233280;
    };

    const diag1 = [];
    const diag2 = [];

    for (let i = 0; i < nPairs; i++) {
      const death1 = random() * 0.5 + 0.5;
      diag1.push({ dimension: 0, birth: 0, death: death1 });
      diag2.push({ dimension: 0, birth: 0, death: death1 + random() * 0.1 - 0.05 });
    }

    const start = performance.now();
    const distance = this.gudhi.computeBottleneckDistance(diag1, diag2);
    const duration = performance.now() - start;

    return {
      n_pairs: nPairs,
      distance: distance,
      duration_ms: duration
    };
  }

  benchmarkWasserstein(nPairs, q = 2) {
    /**Benchmark Wasserstein distance computation*/
    // Generate two similar diagrams
    let seed = 42;
    const random = () => {
      seed = (seed * 9301 + 49297) % 233280;
      return seed / 233280;
    };

    const diag1 = [];
    const diag2 = [];

    for (let i = 0; i < nPairs; i++) {
      const death1 = random() * 0.5 + 0.5;
      diag1.push({ dimension: 0, birth: 0, death: death1 });
      diag2.push({ dimension: 0, birth: 0, death: death1 + random() * 0.1 - 0.05 });
    }

    const start = performance.now();
    const distance = this.gudhi.computeWassersteinDistance(diag1, diag2, q);
    const duration = performance.now() - start;

    return {
      n_pairs: nPairs,
      q: q,
      distance: distance,
      duration_ms: duration
    };
  }

  benchmarkBettiCurve(nPoints) {
    /**Benchmark Betti curve computation*/
    const points = this.generatePoints2D(nPoints);
    const complex = this.gudhi.computeRipsComplex(points, 2, 2.0, 2);
    const filtrationValues = [0, 0.5, 1.0, 1.5, 2.0];

    const start = performance.now();
    const bettiCurve = this.gudhi.computeBettiCurve(complex.simplices, filtrationValues);
    const duration = performance.now() - start;

    return {
      n_points: nPoints,
      n_filtration_values: filtrationValues.length,
      duration_ms: duration
    };
  }

  benchmarkPersistenceLandscape(nPairs) {
    /**Benchmark persistence landscape computation*/
    // Generate diagram
    let seed = 42;
    const random = () => {
      seed = (seed * 9301 + 49297) % 233280;
      return seed / 233280;
    };

    const diagram = [];
    for (let i = 0; i < nPairs; i++) {
      const birth = random();
      const death = birth + random() * 0.5;
      diagram.push({ dimension: 1, birth: birth, death: death });
    }

    const evaluationPoints = Array.from({ length: 100 }, (_, i) => i * 0.01);

    const start = performance.now();
    const landscape = this.gudhi.computePersistenceLandscape(diagram, 1, evaluationPoints);
    const duration = performance.now() - start;

    return {
      n_pairs: nPairs,
      n_eval_points: evaluationPoints.length,
      duration_ms: duration
    };
  }

  benchmarkPersistenceImage(nPairs) {
    /**Benchmark persistence image computation*/
    // Generate diagram
    let seed = 42;
    const random = () => {
      seed = (seed * 9301 + 49297) % 233280;
      return seed / 233280;
    };

    const diagram = [];
    for (let i = 0; i < nPairs; i++) {
      const birth = random();
      const death = birth + random() * 0.5;
      diagram.push({ dimension: 1, birth: birth, death: death });
    }

    const start = performance.now();
    const image = this.gudhi.computePersistenceImage(diagram, [20, 20], 'auto', 0.1);
    const duration = performance.now() - start;

    return {
      n_pairs: nPairs,
      resolution: '20x20',
      duration_ms: duration,
      image_pixels: image.image.length
    };
  }

  async runAllBenchmarks() {
    /**Run complete benchmark suite*/
    console.log('='.repeat(70));
    console.log('GUDHI-WASM Performance Benchmark');
    console.log('='.repeat(70));

    // Rips Complex - various sizes (reduced max to avoid memory limits)
    console.log('\n1. Rips Complex Construction');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200]) {  // Removed 500 to avoid memory limits
      const result = this.benchmarkRipsComplex(n);
      this.results.rips_complex.push(result);
      console.log(`  ${String(n).padStart(4)} points: ${result.duration_ms.toFixed(2).padStart(8)} ms | ` +
                  `${String(result.n_simplices).padStart(6)} simplices | ` +
                  `${result.throughput_points_per_sec.toFixed(0).padStart(8)} pts/sec`);
    }

    // Cubical Complex
    console.log('\n2. Cubical Complex (2D Images)');
    console.log('-'.repeat(70));
    for (const size of [10, 20, 50, 100]) {
      const result = this.benchmarkCubicalComplex(size);
      this.results.cubical_complex.push(result);
      console.log(`  ${result.image_size.padStart(8)}: ${result.duration_ms.toFixed(2).padStart(8)} ms | ` +
                  `${String(result.n_cells).padStart(6)} cells | ` +
                  `${result.throughput_cells_per_sec.toFixed(0).padStart(10)} cells/sec`);
    }

    // Persistence Computation
    console.log('\n3. Persistent Homology Computation');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200]) {
      const result = this.benchmarkPersistence(n);
      this.results.persistence.push(result);
      console.log(`  ${String(n).padStart(4)} points: ${result.duration_ms.toFixed(2).padStart(8)} ms | ` +
                  `${String(result.n_simplices).padStart(6)} simplices | ` +
                  `${String(result.n_pairs).padStart(4)} pairs`);
    }

    // Bottleneck Distance
    console.log('\n4. Bottleneck Distance');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200, 500]) {
      const result = this.benchmarkBottleneck(n);
      this.results.bottleneck.push(result);
      console.log(`  ${String(n).padStart(4)} pairs: ${result.duration_ms.toFixed(2).padStart(8)} ms | ` +
                  `distance = ${result.distance.toFixed(6)}`);
    }

    // Wasserstein Distance
    console.log('\n5. Wasserstein Distance (q=2)');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200, 500]) {
      const result = this.benchmarkWasserstein(n, 2);
      this.results.wasserstein.push(result);
      console.log(`  ${String(n).padStart(4)} pairs: ${result.duration_ms.toFixed(2).padStart(8)} ms | ` +
                  `distance = ${result.distance.toFixed(6)}`);
    }

    // Betti Curve
    console.log('\n6. Betti Curve (5 filtration values)');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200]) {  // Reduced to avoid memory limits
      const result = this.benchmarkBettiCurve(n);
      this.results.betti_curve.push(result);
      console.log(`  ${String(n).padStart(4)} points: ${result.duration_ms.toFixed(2).padStart(8)} ms`);
    }

    // Persistence Landscape
    console.log('\n7. Persistence Landscape (100 eval points)');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200, 500]) {
      const result = this.benchmarkPersistenceLandscape(n);
      this.results.persistence_landscape.push(result);
      console.log(`  ${String(n).padStart(4)} pairs: ${result.duration_ms.toFixed(2).padStart(8)} ms`);
    }

    // Persistence Image
    console.log('\n8. Persistence Image (20x20)');
    console.log('-'.repeat(70));
    for (const n of [10, 50, 100, 200, 500]) {
      const result = this.benchmarkPersistenceImage(n);
      this.results.persistence_image.push(result);
      console.log(`  ${String(n).padStart(4)} pairs: ${result.duration_ms.toFixed(2).padStart(8)} ms`);
    }

    console.log('\n' + '='.repeat(70));

    // Save results to JSON
    writeFileSync('benchmarks/benchmark_results_wasm.json', JSON.stringify(this.results, null, 2));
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
