/**
 * Core type definitions for tda-wasm
 *
 * These types are used across all modules for consistency.
 */
/**
 * 3D point with weight for weighted alpha complexes
 */
export interface Point3D {
    x: number;
    y: number;
    z: number;
    weight: number;
}
/**
 * Alias for Point3D (backwards compatibility)
 */
export interface WeightedPoint3D extends Point3D {
}
/**
 * Simplex representation with vertices and filtration value
 */
export interface Simplex {
    vertices: number[];
    filtration: number;
}
/**
 * Result from simplicial complex computation
 */
export interface AlphaComplexResult {
    simplices: Simplex[];
    vertices: number;
    dimension: number;
    dimensionCounts: Record<number, number>;
}
/**
 * Emscripten module options for initialization
 */
export interface ModuleOptions {
    /** Custom locateFile function for WASM file loading */
    locateFile?: (path: string) => string;
    /** Pre-loaded WASM binary */
    wasmBinary?: ArrayBuffer | Uint8Array;
    /** Callback when runtime is initialized */
    onRuntimeInitialized?: () => void;
    /** Custom print function */
    print?: (text: string) => void;
    /** Custom error print function */
    printErr?: (text: string) => void;
}
/**
 * Validation error with error code and details
 */
export interface ValidationError extends Error {
    code: 'INVALID_INPUT' | 'INVALID_DIMENSIONS' | 'INVALID_WEIGHTS' | 'COMPUTATION_FAILED';
    details?: string;
}
/**
 * Legacy module interface (for backwards compatibility)
 */
export interface GudhiAlphaModule {
    computeWeightedAlphaComplex3D(coords: any): any;
}
/**
 * Validates that coordinates array has correct format for 3D weighted points
 * @param coords - Flat array [x, y, z, weight, ...]
 * @throws {ValidationError} If validation fails
 */
export declare function validateCoordinates(coords: number[]): void;
/**
 * Converts Point3D array to flat coordinate array
 * @param points - Array of 3D points with weights
 * @returns Flat array [x0, y0, z0, w0, x1, y1, z1, w1, ...]
 */
export declare function pointsToCoordinates(points: Point3D[]): number[];
/**
 * Converts flat coordinate array back to Point3D array
 * @param coords - Flat array [x0, y0, z0, w0, x1, y1, z1, w1, ...]
 * @returns Array of Point3D objects
 */
export declare function coordinatesToPoints(coords: number[]): Point3D[];
/**
 * Result from cubical complex computation
 */
export interface CubicalComplexResult {
    /** Cells with filtration values (cell_id as single-element vertex array) */
    simplices: Simplex[];
    /** Grid dimensions used */
    dimensions: number[];
    /** Total number of cells */
    totalCells: number;
}
/**
 * Validates cubical complex input dimensions and data
 * @throws {ValidationError} If validation fails
 */
export declare function validateCubicalInput(dimensions: number[], data: number[]): void;
/**
 * Zigzag persistence bar indexed by operation number
 */
export interface ZigzagBar {
    /** Homological dimension (0=components, 1=loops, 2=voids, etc.) */
    dimension: number;
    /** Operation index when the feature was born */
    birth_index: number;
    /** Operation index when the feature died (-1 for infinite/essential features) */
    death_index: number;
}
/**
 * Filtered zigzag persistence bar indexed by filtration value
 */
export interface FilteredZigzagBar {
    /** Homological dimension (0=components, 1=loops, 2=voids, etc.) */
    dimension: number;
    /** Filtration value when the feature was born */
    birth_value: number;
    /** Filtration value when the feature died (Infinity for essential features) */
    death_value: number;
}
/**
 * Operation type for zigzag persistence
 */
export declare enum ZigzagOpType {
    INSERT = 0,
    REMOVE = 1
}
/**
 * Zigzag operation descriptor
 */
export interface ZigzagOperation {
    /** Operation type: 0 = insert, 1 = remove */
    op_type: ZigzagOpType;
    /** Unique cell identifier */
    cell_id: number;
    /** Boundary cell IDs (empty for vertices, empty for remove operations) */
    boundary: number[];
    /** Cell dimension */
    dimension: number;
    /** Filtration value (for filtered zigzag) */
    filtration: number;
}
/**
 * Result from zigzag persistence computation
 */
export interface ZigzagPersistenceResult {
    /** Persistence bars */
    bars: ZigzagBar[];
    /** Number of operations processed */
    numOperations: number;
}
/**
 * Result from filtered zigzag persistence computation
 */
export interface FilteredZigzagPersistenceResult {
    /** Persistence bars with filtration values */
    bars: FilteredZigzagBar[];
    /** Number of operations processed */
    numOperations: number;
}
/**
 * Creates an insert operation for zigzag persistence
 * @param cellId - Unique identifier for the cell
 * @param boundary - Array of cell IDs forming the boundary (empty for vertices)
 * @param dimension - Dimension of the cell (0 for vertices, 1 for edges, etc.)
 * @param filtration - Filtration value (optional, for filtered zigzag)
 */
export declare function createInsertOp(cellId: number, boundary: number[], dimension: number, filtration?: number): ZigzagOperation;
/**
 * Creates a remove operation for zigzag persistence
 * @param cellId - Identifier of the cell to remove
 * @param filtration - Filtration value (optional, for filtered zigzag)
 */
export declare function createRemoveOp(cellId: number, filtration?: number): ZigzagOperation;
/**
 * Converts zigzag operations to flat array format for WASM
 * Format: [op_type, cell_id, dimension, filtration, boundary_size, boundary...]
 */
export declare function operationsToFlat(operations: ZigzagOperation[]): number[];
/**
 * Validates zigzag operations
 * @throws {ValidationError} If validation fails
 */
export declare function validateZigzagOperations(operations: ZigzagOperation[]): void;
//# sourceMappingURL=types.d.ts.map