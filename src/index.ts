/**
 * TypeScript wrapper for GUDHI WASM Alpha Complex
 *
 * Provides a high-level interface for computing weighted alpha complexes
 * using the WebAssembly-compiled GUDHI library.
 */

// @ts-ignore - WASM module generated at build time
import createModule from '../dist/alpha_wasm.mjs';
import type { GudhiAlphaModule, ModuleOptions } from './types.js';
import {
  Point3D,
  Simplex,
  AlphaComplexResult,
  ValidationError,
  validateCoordinates,
  pointsToCoordinates,
  coordinatesToPoints
} from './types.js';

/**
 * Configuration options for the GUDHI Alpha Complex wrapper
 */
export interface GudhiAlphaOptions extends ModuleOptions {
  /** Custom locateFile function for WASM file loading */
  locateFile?: (path: string) => string;
  /** Callback when module is initialized */
  onRuntimeInitialized?: () => void;
}

/**
 * Main class for computing weighted alpha complexes using GUDHI WebAssembly
 */
export class GudhiAlphaComplex {
  private module: GudhiAlphaModule | null = null;
  private initialized = false;

  /**
   * Initialize the GUDHI WebAssembly module
   * @param options - Configuration options
   */
  async initialize(options: GudhiAlphaOptions = {}): Promise<void> {
    if (this.initialized) {
      throw new Error('GudhiAlphaComplex is already initialized');
    }

    try {
      this.module = await createModule(options) as GudhiAlphaModule;
      this.initialized = true;

      if (options.onRuntimeInitialized) {
        options.onRuntimeInitialized();
      }
    } catch (error) {
      const err = error as Error;
      throw new Error(`Failed to initialize GUDHI WebAssembly module: ${err.message}`);
    }
  }

  /**
   * Check if the module is initialized and ready for use
   */
  isInitialized(): boolean {
    return this.initialized && this.module !== null;
  }

  /**
   * Compute weighted alpha complex from 3D points with weights
   * @param points - Array of 3D points with weights
   * @returns Alpha complex computation results
   * @throws {ValidationError} If input is invalid
   * @throws {Error} If module is not initialized or computation fails
   */
  computeWeightedAlphaComplex(points: Point3D[]): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('GUDHI WebAssembly module is not initialized. Call initialize() first.');
    }

    // Validate and convert input
    const coords = pointsToCoordinates(points);

    try {
      // Convert JavaScript array to VectorDouble for Emscripten
      const vectorCoords = new (this.module as any).VectorDouble();
      for (const coord of coords) {
        vectorCoords.push_back(coord);
      }

      // Perform computation using WASM module
      // Note: The actual return type is VectorSimplexData (Emscripten vector), not Simplex[]
      const simplicesVector = this.module.computeWeightedAlphaComplex3D(vectorCoords) as any;

      // Clean up the input vector
      vectorCoords.delete();

      // Convert VectorSimplexData to JavaScript array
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

      // Clean up the result vector
      simplicesVector.delete();

      // Analyze results
      const vertices = new Set<number>();
      const dimensionCounts: Record<number, number> = {};

      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertices.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertices.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };

    } catch (error) {
      const err = error as Error;
      const validationError = error as ValidationError;
      if (validationError.code) {
        throw validationError;
      }

      const computationError = new Error(`Alpha complex computation failed: ${err.message}`) as ValidationError;
      computationError.code = 'COMPUTATION_FAILED';
      computationError.details = err.message;
      throw computationError;
    }
  }

  /**
   * Compute weighted alpha complex from flat coordinate array
   * @param coords - Flat array [x0, y0, z0, w0, x1, y1, z1, w1, ...]
   * @returns Alpha complex computation results
   * @throws {ValidationError} If input is invalid
   * @throws {Error} If module is not initialized or computation fails
   */
  computeWeightedAlphaComplexFromCoords(coords: number[]): AlphaComplexResult {
    // Validate coordinates first
    validateCoordinates(coords);

    // Convert to Point3D array for consistent interface
    const points = coordinatesToPoints(coords);

    return this.computeWeightedAlphaComplex(points);
  }

  /**
   * Get module information
   */
  getInfo(): { initialized: boolean; module: string } {
    return {
      initialized: this.initialized,
      module: 'GUDHI WebAssembly Alpha Complex'
    };
  }

  /**
   * Clean up resources (if needed in future versions)
   */
  dispose(): void {
    this.module = null;
    this.initialized = false;
  }
}

// Default instance for convenience
let defaultInstance: GudhiAlphaComplex | null = null;

/**
 * Get or create the default GUDHI Alpha Complex instance
 * @param options - Initialization options (only used if instance doesn't exist)
 * @returns Default GudhiAlphaComplex instance
 */
export async function getDefaultInstance(options: GudhiAlphaOptions = {}): Promise<GudhiAlphaComplex> {
  if (!defaultInstance) {
    defaultInstance = new GudhiAlphaComplex();
    await defaultInstance.initialize(options);
  }
  return defaultInstance;
}

/**
 * Convenience function to compute alpha complex with default instance
 * @param points - Array of 3D points with weights
 * @param options - Initialization options for default instance
 * @returns Alpha complex computation results
 */
export async function computeAlphaComplex(
  points: Point3D[],
  options: GudhiAlphaOptions = {}
): Promise<AlphaComplexResult> {
  const instance = await getDefaultInstance(options);
  return instance.computeWeightedAlphaComplex(points);
}

/**
 * Convenience function to compute alpha complex from coordinates
 * @param coords - Flat array [x0, y0, z0, w0, x1, y1, z1, w1, ...]
 * @param options - Initialization options for default instance
 * @returns Alpha complex computation results
 */
export async function computeAlphaComplexFromCoords(
  coords: number[],
  options: GudhiAlphaOptions = {}
): Promise<AlphaComplexResult> {
  const instance = await getDefaultInstance(options);
  return instance.computeWeightedAlphaComplexFromCoords(coords);
}

// Export types for external use
export * from './types.js';

