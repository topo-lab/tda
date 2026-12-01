/**
 * The data and the computation of the prepared complex figure (PreparedComplexExample.tsx): a filtered
 * six-vertex triangulation of the real projective plane, prepared once with `prepareComplex`, and each query
 * of the handle beside the same `persistence` call on the plain complex. Pure apart from the modules passed in,
 * so the integration test runs the figure's own calls.
 */
import type * as Tda from "@topolab/tda";
import type * as Experimental from "@topolab/tda/experimental";
import { diagramPairs, type Pair } from "./live-figure.ts";

/** The ten triangles of the six-vertex projective plane, in the order they enter. */
export const RP2_TRIANGLES: readonly (readonly [number, number, number])[] = [
  [0, 1, 2],
  [0, 2, 3],
  [0, 3, 4],
  [0, 4, 5],
  [0, 1, 5],
  [1, 2, 4],
  [2, 3, 5],
  [1, 3, 4],
  [1, 3, 5],
  [2, 4, 5],
];

/** Its fifteen edges, in the order they first appear in the triangles. */
export const RP2_EDGES: readonly (readonly [number, number])[] = (() => {
  const out: [number, number][] = [];
  const seen = new Set<string>();
  for (const [a, b, c] of RP2_TRIANGLES)
    for (const e of [
      [a, b],
      [a, c],
      [b, c],
    ] as [number, number][]) {
      const k = e.join(",");
      if (!seen.has(k)) {
        seen.add(k);
        out.push(e);
      }
    }
  return out;
})();

/** Vertex i enters at i / 10, edge j at 1 + j / 10, triangle k at 3 + k / 4. */
export function rp2Simplices(): { vertices: number[]; filtration: number }[] {
  return [
    ...[0, 1, 2, 3, 4, 5].map((i) => ({ vertices: [i], filtration: i / 10 })),
    ...RP2_EDGES.map((e, j) => ({ vertices: [...e], filtration: 1 + j / 10 })),
    ...RP2_TRIANGLES.map((t, k) => ({ vertices: [...t], filtration: 3 + k / 4 })),
  ];
}

export const COEFFS = [2, 3, 5, 7] as const;
export const DEFAULT_COEFF = 2;
export const MIN_PERSISTENCE_MAX = 3;
export const MIN_PERSISTENCE_STEP = 0.25;
export const DIAGRAM_MAX = 6;

export interface PreparedQuery {
  pairs: Pair[];
  /** Pairs per dimension, H0 to H2. */
  counts: number[];
  /** The time per call of the handle's query and of `persistence` on the plain complex, in ms (median over the batches). */
  preparedMs: number;
  plainMs: number;
  /** Whether both calls returned the same pairs, bit for bit. */
  same: boolean;
}

/** The median of a non-empty list. */
export function median(xs: readonly number[]): number {
  const s = [...xs].sort((a, b) => a - b);
  const m = s.length >> 1;
  return s.length % 2 ? s[m]! : (s[m - 1]! + s[m]!) / 2;
}

/** Batches and calls per batch of the timing: a call of this size is too short to time alone. */
export const TIMING_BATCHES = 5;
export const TIMING_CALLS = 20;

/**
 * One query: `prepared.persistence(opts)` and `persistence(complex, opts)`, compared, then each timed per call
 * as the median over `TIMING_BATCHES` alternating batches of `TIMING_CALLS` calls.
 */
export function queryPrepared(
  tda: typeof Tda,
  prepared: Experimental.PreparedComplex,
  complex: Tda.Complex,
  coeff: number,
  minPersistence: number,
): PreparedQuery {
  const opts = { coeff, minPersistence };
  const d = prepared.persistence(opts);
  const e = tda.persistence(complex, opts);
  const a: number[] = [];
  const b: number[] = [];
  for (let r = 0; r < TIMING_BATCHES; r++) {
    const t0 = performance.now();
    for (let i = 0; i < TIMING_CALLS; i++) prepared.persistence(opts);
    const t1 = performance.now();
    for (let i = 0; i < TIMING_CALLS; i++) tda.persistence(complex, opts);
    const t2 = performance.now();
    a.push((t1 - t0) / TIMING_CALLS);
    b.push((t2 - t1) / TIMING_CALLS);
  }
  const same =
    d.pairs.length === e.pairs.length &&
    d.pairs.every((p, k) => p.length === e.pairs[k]!.length && p.every((x, i) => Object.is(x, e.pairs[k]![i])));
  return {
    pairs: diagramPairs(d.pairs, 2),
    counts: [0, 1, 2].map((k) => (d.pairs[k]?.length ?? 0) / 2),
    preparedMs: median(a),
    plainMs: median(b),
    same,
  };
}

/**
 * The disc picture of the projective plane: vertex 0 at the centre, 1 to 5 on a pentagon, and the outer copy
 * of the vertex opposite each pentagon edge; opposite points of the boundary are the same point.
 */
export const RP2_INNER: readonly (readonly [number, number])[] = [
  [0, 0],
  ...[1, 2, 3, 4, 5].map((k) => {
    const a = Math.PI / 2 + ((k - 1) * 2 * Math.PI) / 5;
    return [Math.cos(a), Math.sin(a)] as const;
  }),
];

/** Outer copies: for pentagon edge (k, k + 1) the vertex `OPPOSITE[k − 1]`, drawn at radius 1.75 on the edge's bisector. */
export const RP2_OPPOSITE = [4, 5, 1, 2, 3] as const;
export const RP2_OUTER: readonly { vertex: number; at: readonly [number, number]; edge: readonly [number, number] }[] =
  RP2_OPPOSITE.map((v, i) => {
    const a = Math.PI / 2 + ((i + 0.5) * 2 * Math.PI) / 5;
    const k = i + 1;
    return { vertex: v, at: [1.75 * Math.cos(a), 1.75 * Math.sin(a)] as const, edge: [k, (k % 5) + 1] as const };
  });
