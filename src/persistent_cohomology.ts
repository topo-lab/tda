/**
 * TypeScript wrapper for GUDHI Persistent Cohomology WASM Module
 *
 * Provides persistent homology computation on simplicial complexes
 */

// @ts-ignore - WASM module generated at build time
import createModule from '../dist/persistent_cohomology.mjs';
import {
  GudhiPersistentCohomologyModule,
  PersistencePair,
  PersistenceResult,
  BettiNumbers,
  createPersistenceDiagram,
  PersistenceDiagram
} from './persistent_cohomology_types.js';
import {
  Point3D,
  Simplex,
  AlphaComplexResult,
  ValidationError,
  ModuleOptions,
  pointsToCoordinates
} from './types.js';

/**
 * Main class for GUDHI Persistent Cohomology operations using WebAssembly
 */
export class GudhiPersistentCohomology {
  private module: GudhiPersistentCohomologyModule | null = null;
  private initialized = false;

  /**
   * Initialize the GUDHI Persistent Cohomology WebAssembly module
   */
  async initialize(options: ModuleOptions = {}): Promise<void> {
    if (this.initialized) {
      throw new Error('GudhiPersistentCohomology is already initialized');
    }

    try {
      // Node.js ES6 module polyfill for Emscripten
      if (typeof process !== 'undefined' && process.versions && process.versions.node) {
        // Running in Node.js - provide require polyfill and load WASM binary
        const { createRequire } = await import('node:module');
        const { fileURLToPath } = await import('node:url');
        const { dirname, join } = await import('node:path');
        const { readFile } = await import('node:fs/promises');

        if (typeof (globalThis as any).require === 'undefined') {
          const __filename = fileURLToPath(import.meta.url);
          const __dirname = dirname(__filename);
          (globalThis as any).require = createRequire(import.meta.url);
          (globalThis as any).__filename = __filename;
          (globalThis as any).__dirname = __dirname;
        }

        // Load WASM binary directly for Node.js ES6 modules
        if (!options.wasmBinary) {
          const __dirname = dirname(fileURLToPath(import.meta.url));
          const wasmPath = join(__dirname, 'persistent_cohomology.wasm');
          options.wasmBinary = await readFile(wasmPath);
        }
      }

      this.module = await createModule(options) as GudhiPersistentCohomologyModule;
      this.initialized = true;

      if (options.onRuntimeInitialized) {
        options.onRuntimeInitialized();
      }
    } catch (error) {
      const err = error as Error;
      throw new Error(`Failed to initialize GUDHI Comprehensive module: ${err.message}`);
    }
  }

  /**
   * Check if the module is initialized
   */
  isInitialized(): boolean {
    return this.initialized && this.module !== null;
  }

  /**
   * Compute weighted alpha complex from 3D points with weights
   */
  computeWeightedAlphaComplex(points: Point3D[]): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    const coords = pointsToCoordinates(points);

    try {
      const vectorCoords = new (this.module as any).VectorDouble();
      for (const coord of coords) {
        vectorCoords.push_back(coord);
      }

      const simplicesVector = this.module.computeWeightedAlphaComplex3D(vectorCoords) as any;
      vectorCoords.delete();

      const simplices: Simplex[] = [];
      for (let i = 0; i < simplicesVector.size(); i++) {
        const simplex = simplicesVector.get(i);
        const vertices: number[] = [];
        for (let j = 0; j < simplex.vertices.size(); j++) {
          vertices.push(simplex.vertices.get(j));
        }
        simplices.push({
          vertices,
          filtration: simplex.filtration
        });
      }

      simplicesVector.delete();

      // Analyze results
      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};

      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };

    } catch (error) {
      const err = error as Error;
      throw new Error(`Alpha complex computation failed: ${err.message}`);
    }
  }

  /**
   * Compute Rips complex from point cloud
   * @param points Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...]
   * @param dimension Spatial dimension (2 for 2D, 3 for 3D, etc.)
   * @param maxEdgeLength Maximum distance for edges
   * @param maxSimplexDimension Maximum simplex dimension (default: 3)
   */
  computeRipsComplex(
    points: number[],
    dimension: number,
    maxEdgeLength: number,
    maxSimplexDimension: number = 3
  ): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    if (points.length % dimension !== 0) {
      throw new Error(`Points array length (${points.length}) must be multiple of dimension (${dimension})`);
    }

    if (dimension <= 0) {
      throw new Error(`Dimension must be positive, got ${dimension}`);
    }

    if (maxEdgeLength <= 0) {
      throw new Error(`Max edge length must be positive, got ${maxEdgeLength}`);
    }

    try {
      const vectorPoints = new (this.module as any).VectorDouble();
      for (const coord of points) {
        vectorPoints.push_back(coord);
      }

      const simplicesVector = this.module.computeRipsComplex(
        vectorPoints,
        dimension,
        maxEdgeLength,
        maxSimplexDimension
      );
      vectorPoints.delete();

      const simplices: Simplex[] = [];
      for (let i = 0; i < simplicesVector.size(); i++) {
        const simplex = simplicesVector.get(i);
        const vertices: number[] = [];
        for (let j = 0; j < simplex.vertices.size(); j++) {
          vertices.push(simplex.vertices.get(j));
        }
        simplices.push({
          vertices,
          filtration: simplex.filtration
        });
      }

      simplicesVector.delete();

      // Analyze results
      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};

      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };

    } catch (error) {
      const err = error as Error;
      throw new Error(`Rips complex computation failed: ${err.message}`);
    }
  }

  /**
   * Compute Rips complex from pre-computed distance matrix
   * @param distanceMatrix Flattened distance matrix [d(0,0), d(0,1), ..., d(n-1,n-1)]
   * @param numPoints Number of points
   * @param maxEdgeLength Maximum distance for edges
   * @param maxSimplexDimension Maximum simplex dimension (default: 3)
   */
  computeRipsComplexFromDistanceMatrix(
    distanceMatrix: number[],
    numPoints: number,
    maxEdgeLength: number,
    maxSimplexDimension: number = 3
  ): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    if (distanceMatrix.length !== numPoints * numPoints) {
      throw new Error(
        `Distance matrix size (${distanceMatrix.length}) must equal numPoints^2 (${numPoints * numPoints})`
      );
    }

    if (numPoints < 2) {
      throw new Error(`Need at least 2 points, got ${numPoints}`);
    }

    if (maxEdgeLength <= 0) {
      throw new Error(`Max edge length must be positive, got ${maxEdgeLength}`);
    }

    try {
      const vectorDistances = new (this.module as any).VectorDouble();
      for (const dist of distanceMatrix) {
        vectorDistances.push_back(dist);
      }

      const simplicesVector = this.module.computeRipsComplexFromDistanceMatrix(
        vectorDistances,
        numPoints,
        maxEdgeLength,
        maxSimplexDimension
      );
      vectorDistances.delete();

      const simplices: Simplex[] = [];
      for (let i = 0; i < simplicesVector.size(); i++) {
        const simplex = simplicesVector.get(i);
        const vertices: number[] = [];
        for (let j = 0; j < simplex.vertices.size(); j++) {
          vertices.push(simplex.vertices.get(j));
        }
        simplices.push({
          vertices,
          filtration: simplex.filtration
        });
      }

      simplicesVector.delete();

      // Analyze results
      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};

      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };

    } catch (error) {
      const err = error as Error;
      throw new Error(`Rips complex from distance matrix computation failed: ${err.message}`);
    }
  }

  /**
   * Compute Čech complex from point cloud
   * Uses minimal enclosing ball (MEB) radius for filtration (exact geometry)
   * @param points Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...]
   * @param dimension Spatial dimension (2 for 2D, 3 for 3D, etc.)
   * @param maxRadius Maximum MEB radius threshold
   * @param maxSimplexDimension Maximum simplex dimension (default: 3)
   */
  computeCechComplex(
    points: number[],
    dimension: number,
    maxRadius: number,
    maxSimplexDimension: number = 3
  ): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    // Check dimension first (matches C++ validation order)
    if (dimension <= 0) {
      throw new Error(`Dimension must be positive, got ${dimension}`);
    }

    if (points.length % dimension !== 0) {
      throw new Error(`Points array length (${points.length}) must be multiple of dimension (${dimension})`);
    }

    const numPoints = points.length / dimension;
    if (numPoints < 2) {
      throw new Error(`Need at least 2 points for Čech complex, got ${numPoints}`);
    }

    if (maxRadius <= 0) {
      throw new Error(`Max radius must be positive, got ${maxRadius}`);
    }

    try {
      const vectorPoints = new (this.module as any).VectorDouble();
      for (const coord of points) {
        vectorPoints.push_back(coord);
      }

      const simplicesVector = this.module.computeCechComplex(
        vectorPoints,
        dimension,
        maxRadius,
        maxSimplexDimension
      );
      vectorPoints.delete();

      const simplices: Simplex[] = [];
      for (let i = 0; i < simplicesVector.size(); i++) {
        const simplex = simplicesVector.get(i);
        const vertices: number[] = [];
        for (let j = 0; j < simplex.vertices.size(); j++) {
          vertices.push(simplex.vertices.get(j));
        }
        simplices.push({
          vertices,
          filtration: simplex.filtration
        });
      }

      simplicesVector.delete();

      // Analyze results
      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};

      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };

    } catch (error) {
      const err = error as Error;
      throw new Error(`Čech complex computation failed: ${err.message}`);
    }
  }

  /**
   * Compute persistent homology from simplicial complex
   */
  computePersistence(simplices: Simplex[], coeffField: number = 2): PersistenceResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    if (simplices.length === 0) {
      throw new Error('Cannot compute persistence from empty complex');
    }

    try {
      // Convert simplices to WASM format
      const vectorSimplices = new (this.module as any).VectorSimplexData();

      for (const simplex of simplices) {
        const simplexData = new (this.module as any).SimplexData();
        const vertices = new (this.module as any).VectorInt();

        for (const v of simplex.vertices) {
          vertices.push_back(v);
        }

        simplexData.vertices = vertices;
        simplexData.filtration = simplex.filtration;
        vectorSimplices.push_back(simplexData);
      }

      // Compute persistence
      const pairsVector = this.module.computePersistence(vectorSimplices, coeffField);
      vectorSimplices.delete();

      // Convert to JavaScript array
      const pairs: PersistencePair[] = [];
      for (let i = 0; i < pairsVector.size(); i++) {
        const pair = pairsVector.get(i);
        pairs.push({
          dimension: pair.dimension,
          birth: pair.birth,
          death: pair.death
        });
      }

      pairsVector.delete();

      // Analyze results
      const pairsByDimension: Record<number, number> = {};
      let essentialCount = 0;

      pairs.forEach(pair => {
        pairsByDimension[pair.dimension] = (pairsByDimension[pair.dimension] || 0) + 1;
        if (pair.death === Infinity) {
          essentialCount++;
        }
      });

      const dimension = Math.max(...pairs.map(p => p.dimension), 0);

      return {
        pairs,
        dimension,
        pairsByDimension,
        essentialCount
      };

    } catch (error) {
      const err = error as Error;
      throw new Error(`Persistence computation failed: ${err.message}`);
    }
  }

  /**
   * Compute Betti numbers at a specific filtration value
   */
  computeBettiNumbers(simplices: Simplex[], filtrationValue: number, coeffField: number = 2): BettiNumbers {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    try {
      const vectorSimplices = new (this.module as any).VectorSimplexData();

      for (const simplex of simplices) {
        const simplexData = new (this.module as any).SimplexData();
        const vertices = new (this.module as any).VectorInt();

        for (const v of simplex.vertices) {
          vertices.push_back(v);
        }

        simplexData.vertices = vertices;
        simplexData.filtration = simplex.filtration;
        vectorSimplices.push_back(simplexData);
      }

      const bettiVector = this.module.computeBettiNumbers(vectorSimplices, filtrationValue, coeffField);
      vectorSimplices.delete();

      const betti: number[] = [];
      for (let i = 0; i < bettiVector.size(); i++) {
        betti.push(bettiVector.get(i));
      }

      bettiVector.delete();

      return {
        filtration: filtrationValue,
        betti
      };

    } catch (error) {
      const err = error as Error;
      throw new Error(`Betti numbers computation failed: ${err.message}`);
    }
  }

  /**
   * Compute bottleneck distance between two persistence diagrams
   * @param pairs1 First persistence diagram (array of persistence pairs)
   * @param pairs2 Second persistence diagram (array of persistence pairs)
   * @param epsilon Approximation parameter (0 for exact, >0 for approximation)
   * @returns Bottleneck distance between the two diagrams
   */
  computeBottleneckDistance(pairs1: PersistencePair[], pairs2: PersistencePair[], epsilon: number = 0): number {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    try {
      // Convert to Emscripten vectors
      const vectorPairs1 = new (this.module as any).VectorPersistencePair();
      const vectorPairs2 = new (this.module as any).VectorPersistencePair();

      // PersistencePair is a value_object, push plain objects
      for (const pair of pairs1) {
        vectorPairs1.push_back({ dimension: pair.dimension, birth: pair.birth, death: pair.death });
      }

      for (const pair of pairs2) {
        vectorPairs2.push_back({ dimension: pair.dimension, birth: pair.birth, death: pair.death });
      }

      const distance = this.module.computeBottleneckDistance(vectorPairs1, vectorPairs2, epsilon);

      vectorPairs1.delete();
      vectorPairs2.delete();

      return distance;

    } catch (error) {
      const err = error as Error;
      throw new Error(`Bottleneck distance computation failed: ${err.message}`);
    }
  }

  /**
   * Compute bottleneck distance for a specific dimension only
   * @param pairs1 First persistence diagram
   * @param pairs2 Second persistence diagram
   * @param dimension Only compare features in this dimension
   * @param epsilon Approximation parameter (0 for exact, >0 for approximation)
   * @returns Bottleneck distance for the specified dimension
   */
  computeBottleneckDistanceForDimension(
    pairs1: PersistencePair[],
    pairs2: PersistencePair[],
    dimension: number,
    epsilon: number = 0
  ): number {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    try {
      // Convert to Emscripten vectors
      const vectorPairs1 = new (this.module as any).VectorPersistencePair();
      const vectorPairs2 = new (this.module as any).VectorPersistencePair();

      // PersistencePair is a value_object, push plain objects
      for (const pair of pairs1) {
        vectorPairs1.push_back({ dimension: pair.dimension, birth: pair.birth, death: pair.death });
      }

      for (const pair of pairs2) {
        vectorPairs2.push_back({ dimension: pair.dimension, birth: pair.birth, death: pair.death });
      }

      const distance = this.module.computeBottleneckDistanceForDimension(
        vectorPairs1,
        vectorPairs2,
        dimension,
        epsilon
      );

      vectorPairs1.delete();
      vectorPairs2.delete();

      return distance;

    } catch (error) {
      const err = error as Error;
      throw new Error(`Bottleneck distance computation failed: ${err.message}`);
    }
  }

  /**
   * Compute q-Wasserstein distance between two persistence diagrams
   * @param pairs1 First persistence diagram
   * @param pairs2 Second persistence diagram
   * @param q Wasserstein exponent (1, 2, etc.; use Infinity for bottleneck)
   * @returns q-Wasserstein distance
   */
  computeWassersteinDistance(pairs1: PersistencePair[], pairs2: PersistencePair[], q: number = 2): number {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    try {
      // Convert to Emscripten vectors
      const vectorPairs1 = new (this.module as any).VectorPersistencePair();
      const vectorPairs2 = new (this.module as any).VectorPersistencePair();

      // PersistencePair is a value_object, push plain objects
      for (const pair of pairs1) {
        vectorPairs1.push_back({ dimension: pair.dimension, birth: pair.birth, death: pair.death });
      }

      for (const pair of pairs2) {
        vectorPairs2.push_back({ dimension: pair.dimension, birth: pair.birth, death: pair.death });
      }

      const distance = this.module.computeWassersteinDistance(vectorPairs1, vectorPairs2, q);

      vectorPairs1.delete();
      vectorPairs2.delete();

      return distance;

    } catch (error) {
      const err = error as Error;
      throw new Error(`Wasserstein distance computation failed: ${err.message}`);
    }
  }

  /**
   * Compute q-Wasserstein distance for a specific dimension only
   * @param pairs1 First persistence diagram
   * @param pairs2 Second persistence diagram
   * @param dimension Only compare features in this dimension
   * @param q Wasserstein exponent (1, 2, etc.; use Infinity for bottleneck)
   * @returns q-Wasserstein distance for the specified dimension
   */
  computeWassersteinDistanceForDimension(
    pairs1: PersistencePair[],
    pairs2: PersistencePair[],
    dimension: number,
    q: number = 2
  ): number {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    try {
      // Convert to Emscripten vectors
      const vectorPairs1 = new (this.module as any).VectorPersistencePair();
      const vectorPairs2 = new (this.module as any).VectorPersistencePair();

      // PersistencePair is a value_object, push plain objects
      for (const pair of pairs1) {
        vectorPairs1.push_back({ dimension: pair.dimension, birth: pair.birth, death: pair.death });
      }

      for (const pair of pairs2) {
        vectorPairs2.push_back({ dimension: pair.dimension, birth: pair.birth, death: pair.death });
      }

      const distance = this.module.computeWassersteinDistanceForDimension(
        vectorPairs1,
        vectorPairs2,
        dimension,
        q
      );

      vectorPairs1.delete();
      vectorPairs2.delete();

      return distance;

    } catch (error) {
      const err = error as Error;
      throw new Error(`Wasserstein distance computation failed: ${err.message}`);
    }
  }

  /**
   * Complete TDA pipeline: compute alpha complex + persistent homology
   */
  computeAlphaComplexPersistence(points: Point3D[], coeffField: number = 2): {
    complex: AlphaComplexResult;
    persistence: PersistenceResult;
    diagram: PersistenceDiagram;
  } {
    const complex = this.computeWeightedAlphaComplex(points);
    const persistence = this.computePersistence(complex.simplices, coeffField);
    const diagram = createPersistenceDiagram(persistence.pairs);

    return {
      complex,
      persistence,
      diagram
    };
  }

  /**
   * Complete TDA pipeline: compute Rips complex + persistent homology
   */
  computeRipsComplexPersistence(
    points: number[],
    dimension: number,
    maxEdgeLength: number,
    maxSimplexDimension: number = 3,
    coeffField: number = 2
  ): {
    complex: AlphaComplexResult;
    persistence: PersistenceResult;
    diagram: PersistenceDiagram;
  } {
    const complex = this.computeRipsComplex(points, dimension, maxEdgeLength, maxSimplexDimension);
    const persistence = this.computePersistence(complex.simplices, coeffField);
    const diagram = createPersistenceDiagram(persistence.pairs);

    return {
      complex,
      persistence,
      diagram
    };
  }

  /**
   * Clean up resources
   */
  dispose(): void {
    this.module = null;
    this.initialized = false;
  }
}

// Default instance
let defaultInstance: GudhiPersistentCohomology | null = null;

/**
 * Get or create the default instance
 */
export async function getDefaultInstance(options: ModuleOptions = {}): Promise<GudhiPersistentCohomology> {
  if (!defaultInstance) {
    defaultInstance = new GudhiPersistentCohomology();
    await defaultInstance.initialize(options);
  }
  return defaultInstance;
}

// Export types
export * from './persistent_cohomology_types.js';
export * from './types.js';
