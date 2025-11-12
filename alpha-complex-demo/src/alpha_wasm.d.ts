/**
 * TypeScript definitions for GUDHI Alpha Complex WebAssembly module
 * @module gudhi-alpha-wasm
 */

/**
 * Represents a simplex in the alpha complex
 */
export interface SimplexData {
  /**
   * Vertex indices forming this simplex
   * Length indicates simplex dimension: 1 = vertex, 2 = edge, 3 = triangle, etc.
   */
  vertices: number[];

  /**
   * Filtration value for this simplex
   * Determines when this simplex appears in the filtration
   */
  filtration: number;
}

/**
 * Emscripten module initialization options
 */
export interface ModuleOptions {
  /**
   * Callback to locate WASM files
   * @param path - File name (e.g., 'alpha_wasm.wasm')
   * @returns Full path or URL to the file
   */
  locateFile?: (path: string) => string;

  /**
   * Called when the runtime is initialized
   */
  onRuntimeInitialized?: () => void;

  /**
   * Called on abort
   */
  onAbort?: (reason?: any) => void;

  /**
   * Print function for stdout
   */
  print?: (text: string) => void;

  /**
   * Print function for stderr
   */
  printErr?: (text: string) => void;
}

/**
 * GUDHI Alpha Complex WASM Module
 */
export interface GudhiAlphaModule {
  /**
   * Computes weighted alpha complex from 3D points with weights
   *
   * @param coords - Flat array of coordinates in format: [x0, y0, z0, w0, x1, y1, z1, w1, ...]
   *                 where each point has 4 values: x, y, z (spatial coords) and w (weight)
   * @returns Array of simplices sorted by non-decreasing filtration value
   *
   * @throws {Error} If coords length is not a multiple of 4
   * @throws {Error} If fewer than 1 point is provided
   * @throws {Error} If any weight is negative
   * @throws {Error} If alpha complex construction fails
   *
   * @example
   * ```typescript
   * const coords = [
   *   1, 0, 0, 1.0,   // Point 0: (1,0,0) with weight 1.0
   *   0, 1, 0, 1.0,   // Point 1: (0,1,0) with weight 1.0
   *   0, 0, 1, 1.0,   // Point 2: (0,0,1) with weight 1.0
   * ];
   * const simplices = module.computeWeightedAlphaComplex3D(coords);
   * ```
   */
  computeWeightedAlphaComplex3D(coords: number[]): SimplexData[];
}

/**
 * Factory function to create and initialize the WASM module
 *
 * @param options - Module initialization options
 * @returns Promise that resolves to the initialized module
 *
 * @example
 * ```typescript
 * import createGudhiAlphaModule from './alpha_wasm.mjs';
 *
 * const module = await createGudhiAlphaModule({
 *   locateFile: (path) => `/path/to/${path}`,
 *   onRuntimeInitialized: () => console.log('Ready!')
 * });
 *
 * const simplices = module.computeWeightedAlphaComplex3D([...]);
 * ```
 */
declare function createGudhiAlphaModule(
  options?: ModuleOptions
): Promise<GudhiAlphaModule>;

export default createGudhiAlphaModule;
