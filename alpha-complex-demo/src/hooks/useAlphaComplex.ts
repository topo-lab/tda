import { useState, useEffect, useCallback } from 'react';
import type { SimplexData, GudhiAlphaModule } from '../alpha_wasm';

interface Point3D {
  x: number;
  y: number;
  z: number;
  weight: number;
}

interface UseAlphaComplexResult {
  simplices: SimplexData[];
  isLoading: boolean;
  error: string | null;
  computeComplex: (points: Point3D[]) => void;
  stats: {
    vertices: number;
    edges: number;
    triangles: number;
    tetrahedra: number;
  };
}

export function useAlphaComplex(): UseAlphaComplexResult {
  const [module, setModule] = useState<GudhiAlphaModule | null>(null);
  const [simplices, setSimplices] = useState<SimplexData[]>([]);
  const [isLoading, setIsLoading] = useState(true);
  const [error, setError] = useState<string | null>(null);

  // Load WASM module on mount
  useEffect(() => {
    let mounted = true;

    async function loadModule() {
      try {
        // Dynamic import of the WASM module
        const createModule = (await import('../wasm/alpha_wasm.mjs')).default;

        const wasmModule = await createModule({
          locateFile: (path: string) => new URL(`../wasm/${path}`, import.meta.url).href,
          onRuntimeInitialized: () => {
            console.log('✓ WASM module initialized');
          }
        });

        if (mounted) {
          setModule(wasmModule);
          setIsLoading(false);
        }
      } catch (err) {
        console.error('Failed to load WASM module:', err);
        if (mounted) {
          setError(err instanceof Error ? err.message : 'Failed to load WASM module');
          setIsLoading(false);
        }
      }
    }

    loadModule();

    return () => {
      mounted = false;
    };
  }, []);

  const computeComplex = useCallback((points: Point3D[]) => {
    if (!module) {
      setError('WASM module not loaded');
      return;
    }

    if (points.length === 0) {
      setSimplices([]);
      setError(null);
      return;
    }

    try {
      // Convert points to Emscripten VectorDouble
      const coordsVector = new (module as any).VectorDouble();

      for (const point of points) {
        coordsVector.push_back(point.x);
        coordsVector.push_back(point.y);
        coordsVector.push_back(point.z);
        coordsVector.push_back(point.weight);
      }

      console.log(`Computing alpha complex for ${points.length} points...`);
      const resultVector = module.computeWeightedAlphaComplex3D(coordsVector);

      // Convert Emscripten vector to JavaScript array
      const result: SimplexData[] = [];
      for (let i = 0; i < resultVector.size(); i++) {
        const simplex = resultVector.get(i);
        // Convert vertices vector to array
        const vertices: number[] = [];
        for (let j = 0; j < simplex.vertices.size(); j++) {
          vertices.push(simplex.vertices.get(j));
        }
        result.push({
          vertices,
          filtration: simplex.filtration
        });
      }

      // Clean up
      coordsVector.delete();
      resultVector.delete();

      setSimplices(result);
      setError(null);

      console.log(`✓ Computed ${result.length} simplices`);
    } catch (err) {
      console.error('Error computing alpha complex:', err);
      setError(err instanceof Error ? err.message : 'Computation failed');
      setSimplices([]);
    }
  }, [module]);

  // Compute statistics
  const stats = {
    vertices: simplices.filter(s => s.vertices.length === 1).length,
    edges: simplices.filter(s => s.vertices.length === 2).length,
    triangles: simplices.filter(s => s.vertices.length === 3).length,
    tetrahedra: simplices.filter(s => s.vertices.length === 4).length
  };

  return {
    simplices,
    isLoading,
    error,
    computeComplex,
    stats
  };
}
