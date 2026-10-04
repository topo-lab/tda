import { useState, useEffect, useCallback } from 'react';
import type {
  SimplexData,
  PersistencePair,
  GudhiAlphaModule,
} from '../alpha_wasm';
import wasmUrl from '../../../dist/persistent_cohomology.wasm?url';

interface Point3D {
  x: number;
  y: number;
  z: number;
  weight: number;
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
    h0: number; // Connected components
    h1: number; // Loops
    h2: number; // Voids
  };
}

export function useAlphaComplex(points: Point3D[]): UseAlphaComplexResult {
  const [computedPoints, setComputedPoints] = useState<Point3D[] | null>(null);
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
        // The generated loader and URL-imported binary must come from the same build.
        const createModule = (
          await import('../../../dist/persistent_cohomology.mjs')
        ).default;

        const wasmModule = await createModule({
          locateFile: (path: string) => {
            // Resolve only the binary; a dynamic URL glob also imports declarations.
            return path.endsWith('.wasm') ? wasmUrl : path;
          },
          onRuntimeInitialized: () => {
            console.log('✓ GUDHI WASM module initialized');
          },
        });

        if (mounted) {
          setModule(wasmModule);
          setIsLoading(false);
        }
      } catch (err) {
        console.error('Failed to load WASM module:', err);
        if (mounted) {
          setError(
            err instanceof Error ? err.message : 'Failed to load WASM module'
          );
          setIsLoading(false);
        }
      }
    }

    loadModule();

    return () => {
      mounted = false;
    };
  }, []);

  const computeComplex = useCallback(
    (points: Point3D[]) => {
      // The caller's effect runs on mount, before the module resolves, and again once
      // `module` changes this callback. A load failure is reported by the loader itself.
      if (!module) return;

      setComputedPoints(points);
      if (points.length === 0) {
        setSimplices([]);
        setPersistence([]);
        setError(null);
        return;
      }

      try {
        // Convert points to Emscripten VectorDouble
        const coordsVector = new module.VectorDouble();
        try {
          for (const point of points) {
            coordsVector.push_back(point.x);
            coordsVector.push_back(point.y);
            coordsVector.push_back(point.z);
            coordsVector.push_back(point.weight);
          }

          console.log(`Computing alpha complex for ${points.length} points...`);
          const resultVector =
            module.computeWeightedAlphaComplex3D(coordsVector);

          try {
            // Convert owned Embind handles to JavaScript data before releasing them.
            const result: SimplexData[] = [];
            for (let i = 0; i < resultVector.size(); i++) {
              const simplex = resultVector.get(i);
              try {
                const vertexVector = simplex.vertices;
                try {
                  const vertices: number[] = [];
                  for (let j = 0; j < vertexVector.size(); j++) {
                    vertices.push(vertexVector.get(j));
                  }
                  result.push({
                    vertices,
                    filtration: simplex.filtration,
                  });
                } finally {
                  vertexVector.delete();
                }
              } finally {
                simplex.delete();
              }
            }

            setSimplices(result);
            console.log(`✓ Computed ${result.length} simplices`);

            // Now compute persistence
            if (result.length > 0) {
              try {
                // Reuse the original vector; rebuilding it creates needless owned copies.
                const pairsVector = module.computePersistence(resultVector, 2);
                try {
                  const pairs: PersistencePair[] = [];
                  for (let i = 0; i < pairsVector.size(); i++) {
                    const pair = pairsVector.get(i);
                    pairs.push({
                      dimension: pair.dimension,
                      birth: pair.birth,
                      death: pair.death,
                    });
                  }
                  setPersistence(pairs);
                  console.log(`✓ Computed ${pairs.length} persistence pairs`);
                } finally {
                  pairsVector.delete();
                }
              } catch (persErr) {
                console.warn('Could not compute persistence:', persErr);
                setPersistence([]);
              }
            } else {
              setPersistence([]);
            }

            setError(null);
          } finally {
            resultVector.delete();
          }
        } finally {
          coordsVector.delete();
        }
      } catch (err) {
        console.error('Error computing alpha complex:', err);
        setError(err instanceof Error ? err.message : 'Computation failed');
        setSimplices([]);
        setPersistence([]);
      }
    },
    [module]
  );

  // A new point set renders before its compute effect. Never index the new
  // coordinates with simplices belonging to the previous set.
  const currentSimplices = computedPoints === points ? simplices : [];
  const currentPersistence = computedPoints === points ? persistence : [];

  // Compute statistics
  const stats = {
    vertices: currentSimplices.filter((s) => s.vertices.length === 1).length,
    edges: currentSimplices.filter((s) => s.vertices.length === 2).length,
    triangles: currentSimplices.filter((s) => s.vertices.length === 3).length,
    tetrahedra: currentSimplices.filter((s) => s.vertices.length === 4).length,
  };

  // Persistence statistics
  const persistenceStats = {
    h0: currentPersistence.filter((p) => p.dimension === 0).length,
    h1: currentPersistence.filter((p) => p.dimension === 1).length,
    h2: currentPersistence.filter((p) => p.dimension === 2).length,
  };

  return {
    simplices: currentSimplices,
    persistence: currentPersistence,
    isLoading,
    error,
    computeComplex,
    stats,
    persistenceStats,
  };
}
