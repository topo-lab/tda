/** The engines' flat pairs as a per-dimension diagram (internal). */
import type { Diagram, Scale } from './types.js';

/**
 * The pairs `[dimension, birth, death] * m` of an engine as a {@link Diagram}
 * with one array per dimension from 0 to `top` (or to the highest dimension
 * present, if higher), each `[birth, death, …]` in the engine's order.
 */
export function diagramOf(flat: Float64Array, top: number, scale: Scale, coeff: number): Diagram {
  const counts: number[] = new Array(Math.max(top + 1, 0)).fill(0);
  for (let i = 0; i < flat.length; i += 3) {
    const k = flat[i]!;
    while (counts.length <= k) counts.push(0);
    counts[k]!++;
  }
  const pairs = counts.map((c) => new Float64Array(2 * c));
  const at = new Array(counts.length).fill(0);
  for (let i = 0; i < flat.length; i += 3) {
    const k = flat[i]!;
    const p = pairs[k]!;
    p[at[k]++] = flat[i + 1]!;
    p[at[k]++] = flat[i + 2]!;
  }
  return { pairs, scale, coeff };
}
