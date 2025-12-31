import { useState, useEffect, useCallback } from 'react';
import type { SimplexData, GudhiAlphaModule } from '../alpha_wasm';

interface Point3D {
  x: number;
  y: number;
  z: number;
  weight: number;
}

interface PersistencePair {
  dimension: number;
  birth: number;
  death: number;
}

interface UseAlphaComplexResult {
  simplices: SimplexData[];
  persistence: PersistencePair[];
  isLoading: boolean;
  error: string | null;
  computeComplex: (points: Point3D[]) => void;
  stats: {
    vertices: number;
    edges: number;
    triangles: number;
    tetrahedra: number;
  };
  persistenceStats: {
    h0: number;  // Connected components
    h1: number;  // Loops
    h2: number;  // Voids
  };
}

export function useAlphaComplex(): UseAlphaComplexResult {
  const [module, setModule] = useState<GudhiAlphaModule | null>(null);
  const [simplices, setSimplices] = useState<SimplexData[]>([]);
  const [persistence, setPersistence] = useState<PersistencePair[]>([]);
  const [isLoading, setIsLoading] = useState(true);
  const [error, setError] = useState<string | null>(null);

  // Load WASM module on mount
  useEffect(() => {
    let mounted = true;

    async function loadModule() {
      try {
        // Load the persistent_cohomology WASM module from the main dist folder
        // In production, this should be copied to the public folder or served from a CDN
        // @ts-ignore - WASM module generated at build time
        const createModule = (await import('../../../dist/persistent_cohomology.mjs')).default;

        const wasmModule = await createModule({
          locateFile: (path: string) => {
            // Point to the WASM file in the dist folder
            return new URL(`../../../dist/${path}`, import.meta.url).href;
          },
          onRuntimeInitialized: () => {
            console.log('✓ GUDHI WASM module initialized');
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
      setPersistence([]);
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
      console.log(`✓ Computed ${result.length} simplices`);

      // Now compute persistence
      if (result.length > 0) {
        try {
          // Convert simplices to WASM format for persistence computation
          const vectorSimplices = new (module as any).VectorSimplexData();
          
          for (const simplex of result) {
            const simplexData = new (module as any).SimplexData();
            const vertices = new (module as any).VectorInt();
            
            for (const v of simplex.vertices) {
              vertices.push_back(v);
            }
            
            simplexData.vertices = vertices;
            simplexData.filtration = simplex.filtration;
            vectorSimplices.push_back(simplexData);
          }

          const pairsVector = module.computePersistence(vectorSimplices, 2);
          vectorSimplices.delete();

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

          setPersistence(pairs);
          console.log(`✓ Computed ${pairs.length} persistence pairs`);
        } catch (persErr) {
          console.warn('Could not compute persistence:', persErr);
          setPersistence([]);
        }
      }

      setError(null);
    } catch (err) {
      console.error('Error computing alpha complex:', err);
      setError(err instanceof Error ? err.message : 'Computation failed');
      setSimplices([]);
      setPersistence([]);
    }
  }, [module]);

  // Compute statistics
  const stats = {
    vertices: simplices.filter(s => s.vertices.length === 1).length,
    edges: simplices.filter(s => s.vertices.length === 2).length,
    triangles: simplices.filter(s => s.vertices.length === 3).length,
    tetrahedra: simplices.filter(s => s.vertices.length === 4).length
  };

  // Persistence statistics
  const persistenceStats = {
    h0: persistence.filter(p => p.dimension === 0).length,
    h1: persistence.filter(p => p.dimension === 1).length,
    h2: persistence.filter(p => p.dimension === 2).length
  };

  return {
    simplices,
    persistence,
    isLoading,
    error,
    computeComplex,
    stats,
    persistenceStats
  };
}
