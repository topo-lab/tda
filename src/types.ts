/**
 * TypeScript type definitions for GUDHI WASM Alpha Complex
 */

export interface Point3D {
  x: number;
  y: number;
  z: number;
  weight: number;
}

export interface WeightedPoint3D extends Point3D {}

export interface Simplex {
  vertices: number[];
  filtration: number;
}

export interface AlphaComplexResult {
  simplices: Simplex[];
  vertices: number;
  dimension: number;
  dimensionCounts: Record<number, number>;
}

export interface GudhiAlphaModule {
  computeWeightedAlphaComplex3D(coords: number[]): Simplex[];
}

export interface ModuleOptions {
  locateFile?: (path: string) => string;
  wasmBinary?: ArrayBuffer | Uint8Array;
  onRuntimeInitialized?: () => void;
  print?: (text: string) => void;
  printErr?: (text: string) => void;
}

export interface ValidationError extends Error {
  code: 'INVALID_INPUT' | 'INVALID_DIMENSIONS' | 'INVALID_WEIGHTS' | 'COMPUTATION_FAILED';
  details?: string;
}

/**
 * Validates that coordinates array has correct format for 3D weighted points
 * @param coords - Flat array [x, y, z, weight, ...]
 * @throws {ValidationError} If validation fails
 */
export function validateCoordinates(coords: number[]): void {
  if (!Array.isArray(coords)) {
    throw new Error('coords must be an array') as ValidationError & { code: 'INVALID_INPUT' };
  }

  if (coords.length === 0) {
    throw new Error('coords array cannot be empty') as ValidationError & { code: 'INVALID_INPUT' };
  }

  if (coords.length % 4 !== 0) {
    const error = new Error(
      `coords length must be multiple of 4 (x,y,z,weight per point), got ${coords.length}`
    ) as ValidationError;
    error.code = 'INVALID_DIMENSIONS';
    throw error;
  }

  if (!coords.every(c => typeof c === 'number' && isFinite(c))) {
    const error = new Error('All coordinates must be finite numbers') as ValidationError;
    error.code = 'INVALID_INPUT';
    throw error;
  }

  // Validate weights are non-negative
  for (let i = 3; i < coords.length; i += 4) {
    const weight = coords[i];
    if (weight !== undefined && weight < 0) {
      const error = new Error(
        `Weight at point ${Math.floor(i / 4)} must be non-negative, got ${weight}`
      ) as ValidationError;
      error.code = 'INVALID_WEIGHTS';
      throw error;
    }
  }
}

/**
 * Converts Point3D array to flat coordinate array
 * @param points - Array of 3D points with weights
 * @returns Flat array [x0, y0, z0, w0, x1, y1, z1, w1, ...]
 */
export function pointsToCoordinates(points: Point3D[]): number[] {
  const coords: number[] = [];
  for (const point of points) {
    coords.push(point.x, point.y, point.z, point.weight);
  }
  return coords;
}

/**
 * Converts flat coordinate array back to Point3D array
 * @param coords - Flat array [x0, y0, z0, w0, x1, y1, z1, w1, ...]
 * @returns Array of Point3D objects
 */
export function coordinatesToPoints(coords: number[]): Point3D[] {
  validateCoordinates(coords);
  const points: Point3D[] = [];
  for (let i = 0; i < coords.length; i += 4) {
    const x = coords[i];
    const y = coords[i + 1];
    const z = coords[i + 2];
    const weight = coords[i + 3];

    if (x === undefined || y === undefined || z === undefined || weight === undefined) {
      throw new Error(`Missing coordinate data at index ${i}`);
    }

    points.push({ x, y, z, weight });
  }
  return points;
}

