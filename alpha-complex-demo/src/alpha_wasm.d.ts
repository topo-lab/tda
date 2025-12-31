/**
 * Type definitions for GUDHI Persistent Cohomology WASM Module
 */

export interface SimplexData {
  vertices: number[];
  filtration: number;
}

export interface PersistencePair {
  dimension: number;
  birth: number;
  death: number;
}

export interface GudhiAlphaModule {
  // Alpha Complex
  computeWeightedAlphaComplex3D(coords: any): any;

  // Rips Complex
  computeRipsComplex(points: any, dimension: number, maxEdgeLength: number, maxSimplexDimension?: number): any;

  // Persistence
  computePersistence(simplices: any, coeffField?: number): any;
  computeBettiNumbers(simplices: any, filtrationValue: number, coeffField?: number): any;

  // Vectors
  VectorDouble: any;
  VectorInt: any;
  VectorSimplexData: any;
  VectorPersistencePair: any;
}

declare function createModule(options?: {
  locateFile?: (path: string) => string;
  onRuntimeInitialized?: () => void;
}): Promise<GudhiAlphaModule>;

export default createModule;
