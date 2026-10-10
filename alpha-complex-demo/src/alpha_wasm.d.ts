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

/** Embind vectors are owned handles and must be deleted after use. */
export interface EmbindVector<T> {
  size(): number;
  get(index: number): T;
  push_back(value: T): void;
  delete(): void;
}

/** Both the simplex and each vertices getter result are owned copies. */
export interface EmbindSimplexData {
  vertices: EmbindVector<number>;
  filtration: number;
  delete(): void;
}

/** The subset of the generated module used by this demo. */
export interface GudhiAlphaModule {
  VectorDouble: new () => EmbindVector<number>;
  computeWeightedAlphaComplex3D(
    coords: EmbindVector<number>
  ): EmbindVector<EmbindSimplexData>;
  computePersistence(
    simplices: EmbindVector<EmbindSimplexData>,
    coeffField?: number
  ): EmbindVector<PersistencePair>;
}

export interface ModuleOptions {
  locateFile?: (path: string) => string;
  onRuntimeInitialized?: () => void;
}

declare function createModule(
  options?: ModuleOptions
): Promise<GudhiAlphaModule>;

export default createModule;
