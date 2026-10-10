import { useState, useEffect, useCallback } from 'react';
import { load, alphaPersistence, materialize } from '@topolab/tda-wasm';
import type { Diagram, Simplex } from '@topolab/tda-wasm';

interface Point3D {
  x: number;
  y: number;
  z: number;
  weight: number;
}

/** One interval of the diagram, for the list in the persistence panel. */
export interface PersistencePair {
  dim: number;
  birth: number;
  death: number;
}

interface UseAlphaComplexResult {
  simplices: Simplex[];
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

/** The diagram's pairs as one list, H0 first, in the diagram's order within a dimension. */
function pairsOf(diagram: Diagram): PersistencePair[] {
  const pairs: PersistencePair[] = [];
  diagram.pairs.forEach((p, dim) => {
    for (let i = 0; i < p.length; i += 2) pairs.push({ dim, birth: p[i], death: p[i + 1] });
  });
  return pairs;
}

export function useAlphaComplex(points: Point3D[]): UseAlphaComplexResult {
  const [computedPoints, setComputedPoints] = useState<Point3D[] | null>(null);
  const [ready, setReady] = useState(false);
  const [simplices, setSimplices] = useState<Simplex[]>([]);
  const [persistence, setPersistence] = useState<PersistencePair[]>([]);
  const [isLoading, setIsLoading] = useState(true);
  const [error, setError] = useState<string | null>(null);

  // Load the module on mount. load() reads tda.wasm next to the package's code;
  // Vite serves that file in development and emits it as an asset in a build.
  useEffect(() => {
    let mounted = true;

    load().then(
      () => {
        if (mounted) {
          setReady(true);
          setIsLoading(false);
        }
      },
      (err: unknown) => {
        console.error('Failed to load the WebAssembly module:', err);
        if (mounted) {
          setError(err instanceof Error ? err.message : 'Failed to load the WebAssembly module');
          setIsLoading(false);
        }
      }
    );

    return () => {
      mounted = false;
    };
  }, []);

  const computeComplex = useCallback(
    (points: Point3D[]) => {
      // The caller's effect runs on mount, before the module is loaded, and again once
      // `ready` changes this callback. A load failure is reported by the loader itself.
      if (!ready) return;

      setComputedPoints(points);
      if (points.length === 0) {
        setSimplices([]);
        setPersistence([]);
        setError(null);
        return;
      }

      try {
        const cloud = {
          coords: Float64Array.from(points.flatMap((p) => [p.x, p.y, p.z])),
          d: 3,
        };
        const weights = Float64Array.from(points, (p) => p.weight);
        // One call builds the weighted alpha complex and reduces it; `complex: true`
        // returns the complex with the diagram, for drawing.
        const diagram = alphaPersistence(cloud, { weights, complex: true });
        setSimplices(materialize(diagram.complex!));
        setPersistence(pairsOf(diagram));
        setError(null);
      } catch (err) {
        console.error('Error computing the alpha complex:', err);
        setError(err instanceof Error ? err.message : 'Computation failed');
        setSimplices([]);
        setPersistence([]);
      }
    },
    [ready]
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
    h0: currentPersistence.filter((p) => p.dim === 0).length,
    h1: currentPersistence.filter((p) => p.dim === 1).length,
    h2: currentPersistence.filter((p) => p.dim === 2).length,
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
