/**
 * TypeScript wrapper for GUDHI Persistent Cohomology WASM Module
 *
 * Provides persistent homology computation on simplicial complexes
 */
import { PersistencePair, PersistenceResult, BettiNumbers, PersistenceDiagram } from './persistent_cohomology_types.js';
import { Point3D, Simplex, AlphaComplexResult, CubicalComplexResult, ModuleOptions, ZigzagOperation, ZigzagPersistenceResult, FilteredZigzagPersistenceResult } from './types.js';
/**
 * Main class for GUDHI Persistent Cohomology operations using WebAssembly
 */
export declare class GudhiPersistentCohomology {
    private module;
    private initialized;
    /**
     * Initialize the GUDHI Persistent Cohomology WebAssembly module
     */
    initialize(options?: ModuleOptions): Promise<void>;
    /**
     * Check if the module is initialized
     */
    isInitialized(): boolean;
    /**
     * Build an Emscripten VectorSimplexData from simplices.
     *
     * SimplexData and VectorInt are embind class bindings, so the JS-side
     * temporaries own WASM heap memory. push_back/property assignment copy the
     * underlying C++ values, so each temporary must be deleted after use.
     * The caller is responsible for deleting the returned vector.
     */
    private buildVectorSimplexData;
    /**
     * Compute weighted alpha complex from 3D points with weights
     */
    computeWeightedAlphaComplex(points: Point3D[]): AlphaComplexResult;
    /**
     * Compute Rips complex from point cloud
     * @param points Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...]
     * @param dimension Spatial dimension (2 for 2D, 3 for 3D, etc.)
     * @param maxEdgeLength Maximum distance for edges
     * @param maxSimplexDimension Maximum simplex dimension (default: 3)
     */
    computeRipsComplex(points: number[], dimension: number, maxEdgeLength: number, maxSimplexDimension?: number): AlphaComplexResult;
    /**
     * Compute Rips complex from pre-computed distance matrix
     * @param distanceMatrix Flattened distance matrix [d(0,0), d(0,1), ..., d(n-1,n-1)]
     * @param numPoints Number of points
     * @param maxEdgeLength Maximum distance for edges
     * @param maxSimplexDimension Maximum simplex dimension (default: 3)
     */
    computeRipsComplexFromDistanceMatrix(distanceMatrix: number[], numPoints: number, maxEdgeLength: number, maxSimplexDimension?: number): AlphaComplexResult;
    /**
     * Compute Čech complex from point cloud
     * Uses minimal enclosing ball (MEB) radius for filtration (exact geometry)
     * @param points Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...]
     * @param dimension Spatial dimension (2 for 2D, 3 for 3D, etc.)
     * @param maxRadius Maximum MEB radius threshold
     * @param maxSimplexDimension Maximum simplex dimension (default: 3)
     */
    computeCechComplex(points: number[], dimension: number, maxRadius: number, maxSimplexDimension?: number): AlphaComplexResult;
    /**
     * Compute persistent homology from simplicial complex
     */
    computePersistence(simplices: Simplex[], coeffField?: number): PersistenceResult;
    /**
     * Compute Betti numbers at a specific filtration value
     */
    computeBettiNumbers(simplices: Simplex[], filtrationValue: number, coeffField?: number): BettiNumbers;
    /**
     * Compute bottleneck distance between two persistence diagrams
     * @param pairs1 First persistence diagram (array of persistence pairs)
     * @param pairs2 Second persistence diagram (array of persistence pairs)
     * @param epsilon Approximation parameter (0 for exact, >0 for approximation)
     * @returns Bottleneck distance between the two diagrams
     */
    computeBottleneckDistance(pairs1: PersistencePair[], pairs2: PersistencePair[], epsilon?: number): number;
    /**
     * Compute bottleneck distance for a specific dimension only
     * @param pairs1 First persistence diagram
     * @param pairs2 Second persistence diagram
     * @param dimension Only compare features in this dimension
     * @param epsilon Approximation parameter (0 for exact, >0 for approximation)
     * @returns Bottleneck distance for the specified dimension
     */
    computeBottleneckDistanceForDimension(pairs1: PersistencePair[], pairs2: PersistencePair[], dimension: number, epsilon?: number): number;
    /**
     * Compute q-Wasserstein distance between two persistence diagrams
     * @param pairs1 First persistence diagram
     * @param pairs2 Second persistence diagram
     * @param q Wasserstein exponent (1, 2, etc.; use Infinity for bottleneck)
     * @returns q-Wasserstein distance
     */
    computeWassersteinDistance(pairs1: PersistencePair[], pairs2: PersistencePair[], q?: number): number;
    /**
     * Compute q-Wasserstein distance for a specific dimension only
     * @param pairs1 First persistence diagram
     * @param pairs2 Second persistence diagram
     * @param dimension Only compare features in this dimension
     * @param q Wasserstein exponent (1, 2, etc.; use Infinity for bottleneck)
     * @returns q-Wasserstein distance for the specified dimension
     */
    computeWassersteinDistanceForDimension(pairs1: PersistencePair[], pairs2: PersistencePair[], dimension: number, q?: number): number;
    /**
     * Complete TDA pipeline: compute alpha complex + persistent homology
     */
    computeAlphaComplexPersistence(points: Point3D[], coeffField?: number): {
        complex: AlphaComplexResult;
        persistence: PersistenceResult;
        diagram: PersistenceDiagram;
    };
    /**
     * Complete TDA pipeline: compute Rips complex + persistent homology
     */
    computeRipsComplexPersistence(points: number[], dimension: number, maxEdgeLength: number, maxSimplexDimension?: number, coeffField?: number): {
        complex: AlphaComplexResult;
        persistence: PersistenceResult;
        diagram: PersistenceDiagram;
    };
    /**
     * Compute Betti curve - Betti numbers as a function of filtration value
     *
     * @param simplices - Simplicial complex simplices
     * @param filtrationValues - Array of filtration values at which to compute Betti numbers
     * @param coeffField - Coefficient field (default: 2)
     * @returns Array of Betti number vectors, one per filtration value
     */
    computeBettiCurve(simplices: Simplex[], filtrationValues: number[], coeffField?: number): number[][];
    /**
     * Compute persistence landscape function values
     *
     * Persistence landscapes are functional representations of persistence diagrams.
     * The k-th landscape function is formed by taking the k-th largest value among
     * all "tent functions" at each point.
     *
     * @param pairs - Persistence pairs
     * @param level - Landscape level (1 = first/largest landscape, 2 = second, etc.)
     * @param evaluationPoints - Points at which to evaluate the landscape function
     * @returns Array of landscape function values at evaluation points
     */
    computePersistenceLandscape(pairs: PersistencePair[], level: number, evaluationPoints: number[]): number[];
    /**
     * Compute persistence image representation
     *
     * Converts a persistence diagram into a 2D image using Gaussian kernels.
     * This is useful for machine learning pipelines and visualization.
     *
     * The algorithm:
     * 1. Transforms (birth, death) → (birth, persistence) coordinates
     * 2. Creates a grid in (birth, persistence) space
     * 3. For each persistence pair, computes its weighted Gaussian contribution to each pixel
     * 4. Returns flattened image array (can be reshaped to 2D)
     *
     * @param pairs - Persistence pairs
     * @param resolution - Image resolution as [width, height] or single number for square
     * @param bounds - Grid bounds as {birthMin, birthMax, persMin, persMax} or 'auto'
     * @param sigma - Gaussian kernel bandwidth (default: 0.1)
     * @param weightPower - Weighting function exponent: w(p) = p^weightPower (default: 1.0)
     * @returns Object with {image: number[], width: number, height: number, bounds}
     */
    computePersistenceImage(pairs: PersistencePair[], resolution: number | [number, number], bounds: 'auto' | {
        birthMin: number;
        birthMax: number;
        persMin: number;
        persMax: number;
    }, sigma?: number, weightPower?: number): {
        image: number[];
        width: number;
        height: number;
        bounds: {
            birthMin: number;
            birthMax: number;
            persMin: number;
            persMax: number;
        };
    };
    /**
     * Compute zigzag persistence from a sequence of insert/remove operations
     *
     * Zigzag persistence extends standard persistent homology by allowing both
     * insertions AND removals of simplices. This enables tracking topological
     * features in time-varying data where the complex can both grow and shrink.
     *
     * @param operations - Array of ZigzagOperation objects describing the sequence
     * @returns ZigzagPersistenceResult with bars indexed by operation number
     *
     * @example
     * ```typescript
     * import { createInsertOp, createRemoveOp } from 'gudhi-wasm';
     *
     * const ops = [
     *   createInsertOp(0, [], 0),           // Insert vertex 0
     *   createInsertOp(1, [], 0),           // Insert vertex 1
     *   createInsertOp(2, [0, 1], 1),       // Insert edge (0,1)
     *   createRemoveOp(2),                  // Remove edge
     * ];
     *
     * const result = gudhi.computeZigzagPersistence(ops);
     * console.log(result.bars);  // [{dimension: 0, birth_index: 0, death_index: 2}, ...]
     * ```
     */
    computeZigzagPersistence(operations: ZigzagOperation[]): ZigzagPersistenceResult;
    /**
     * Compute filtered zigzag persistence from a sequence of operations
     *
     * Similar to computeZigzagPersistence but uses filtration values instead of
     * operation indices. Filtration values must be monotonous (always increasing
     * or always decreasing).
     *
     * @param operations - Array of ZigzagOperation objects with filtration values
     * @returns FilteredZigzagPersistenceResult with bars indexed by filtration value
     *
     * @example
     * ```typescript
     * import { createInsertOp, createRemoveOp } from 'gudhi-wasm';
     *
     * const ops = [
     *   createInsertOp(0, [], 0, 0.1),       // Insert vertex at t=0.1
     *   createInsertOp(1, [], 0, 0.2),       // Insert vertex at t=0.2
     *   createInsertOp(2, [0, 1], 1, 0.5),   // Insert edge at t=0.5
     *   createRemoveOp(2, 1.0),              // Remove edge at t=1.0
     * ];
     *
     * const result = gudhi.computeFilteredZigzagPersistence(ops);
     * console.log(result.bars);  // [{dimension: 0, birth_value: 0.1, death_value: 0.5}, ...]
     * ```
     */
    computeFilteredZigzagPersistence(operations: ZigzagOperation[]): FilteredZigzagPersistenceResult;
    /**
     * Compute cubical complex from a multi-dimensional grid.
     *
     * @param dimensions - Array of grid dimensions (e.g. [height, width] for 2D)
     * @param data - Flat array of filtration values in row-major order
     * @returns CubicalComplexResult with cells and filtration values
     *
     * @example
     * ```typescript
     * // 3x3 grid
     * const result = gudhi.computeCubicalComplex([3, 3], [
     *   0, 1, 2,
     *   3, 4, 5,
     *   6, 7, 8
     * ]);
     * ```
     */
    computeCubicalComplex(dimensions: number[], data: number[]): CubicalComplexResult;
    /**
     * Compute cubical complex from 2D image/grid data.
     * Convenience method for images, heatmaps, etc.
     *
     * @param imageData - Flat array of pixel/filtration values (row-major)
     * @param width - Image width (columns)
     * @param height - Image height (rows)
     * @returns CubicalComplexResult
     *
     * @example
     * ```typescript
     * // 4x4 grayscale image
     * const pixels = [0, 50, 100, 150, ...]; // 16 values
     * const result = gudhi.computeCubicalComplex2D(pixels, 4, 4);
     * ```
     */
    computeCubicalComplex2D(imageData: number[], width: number, height: number): CubicalComplexResult;
    /**
     * Compute cubical complex from 3D volume data.
     * Convenience method for medical imaging, voxel grids, etc.
     *
     * @param volumeData - Flat array of voxel values (row-major)
     * @param width - Volume width
     * @param height - Volume height
     * @param depth - Volume depth
     * @returns CubicalComplexResult
     */
    computeCubicalComplex3D(volumeData: number[], width: number, height: number, depth: number): CubicalComplexResult;
    /**
     * Compute persistent homology directly on a cubical complex.
     * Unlike computePersistence (which requires simplicial input), this works
     * natively on grid/image data.
     *
     * @param dimensions - Grid dimensions [height, width] or [depth, height, width]
     * @param data - Flat array of filtration values (row-major)
     * @param coeffField - Coefficient field (default: 2 for Z/2Z)
     * @returns PersistenceResult
     *
     * @example
     * ```typescript
     * const result = gudhi.computeCubicalPersistence([5, 5], imagePixels);
     * console.log(result.pairs); // [{dimension: 0, birth: 0, death: 100}, ...]
     * ```
     */
    computeCubicalPersistence(dimensions: number[], data: number[], coeffField?: number): PersistenceResult;
    /**
     * Compute persistent homology on a 2D image/grid.
     * Convenience method that combines cubical complex construction with persistence.
     *
     * @param imageData - Flat array of pixel/filtration values (row-major)
     * @param width - Image width
     * @param height - Image height
     * @param coeffField - Coefficient field (default: 2)
     * @returns PersistenceResult
     */
    computeCubicalPersistence2D(imageData: number[], width: number, height: number, coeffField?: number): PersistenceResult;
    /**
     * Clean up resources
     */
    dispose(): void;
}
/**
 * Get or create the default instance
 */
export declare function getDefaultInstance(options?: ModuleOptions): Promise<GudhiPersistentCohomology>;
export * from './persistent_cohomology_types.js';
export * from './types.js';
//# sourceMappingURL=persistent_cohomology.d.ts.map