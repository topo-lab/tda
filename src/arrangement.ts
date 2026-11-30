/**
 * The augmented arrangement of a two-parameter persistence module: a native
 * structure that answers barcodes along lines without a reduction per line.
 * Exported only from `@topolab/tda/experimental` (src/experimental.ts).
 */
import { call, module, onUnload } from './load.js';
import { barcodesOf, checked, linesOf } from './two_parameter.js';
import type { FiberedBarcode, Presentation, SliceLine } from './two_parameter.js';

/**
 * The augmented arrangement of a presented module, built once by
 * {@link augmentedArrangement} and held in the module's memory. The object
 * is frozen.
 */
export interface AugmentedArrangement {
  /**
   * The anchors kept, as grades `[x, y, …]`: the least upper bounds of two
   * incomparable grades whose order along a line decides the barcode. Each
   * is a segment of the arrangement in the space of lines.
   */
  readonly anchors: Float64Array;
  /** The number of cells (faces of the arrangement). */
  readonly cells: number;
  /** The number of distinct barcode templates among the cells. */
  readonly templates: number;
  /** `true` once {@link AugmentedArrangement.dispose} or `unload()` has released it. */
  readonly disposed: boolean;
  /**
   * The barcode along a line, or along each line of an array: the same
   * arrays as `fiberedBarcode(presentation, lines)`, read off the template
   * of the line's cell. The results are plain copies that own no wasm
   * memory. Throws an `Error` once the arrangement is disposed.
   */
  fiberedBarcode(line: SliceLine): FiberedBarcode;
  fiberedBarcode(lines: readonly SliceLine[]): FiberedBarcode[];
  /**
   * Releases the native arrangement. Idempotent. Until then it is held by
   * the module's cleanup list, so dropping the last reference does not free
   * it before `unload()`.
   */
  dispose(): void;
}

/**
 * **Experimental.** The augmented arrangement of a presented module
 * (Lesnick and Wright, [reference](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015)):
 * the lines of non-negative slope cut into cells, each with a barcode
 * template, so that the barcode along any line costs locating its cell
 * and one push per grade. Building it costs about one vineyard update per
 * pair of cells and grades exchanged; the number of cells grows with the
 * square of the number of anchors, so a large module is first coarsened
 * (`coarsenPresentation`).
 *
 * Ownership is that of `prepareComplex`: the arrangement is a copy, held
 * until `dispose()` or `unload()`, tied to the module instance (one per
 * thread) that built it; every barcode is an independent copy.
 */
export function augmentedArrangement(presentation: Presentation): AugmentedArrangement {
  module();
  const p = checked(presentation, 'presentation');
  // The native object stays in this closure: no pointer is exposed that could
  // be forged or used after its module is unloaded.
  let raw = call((m) => new m.TwoParameterArrangement(p.xs, p.ys, p.generators, p.relations, p.offsets, p.rows));
  const stats = call(() => raw!.stats());
  const anchors = call(() => raw!.anchors());
  let unregister: (() => void) | undefined;
  // After a trap the handle is abandoned with its instance, never freed in
  // it (see src/prepared.ts).
  const release = (trapped: boolean) => {
    if (raw === null) return;
    const owned = raw;
    raw = null;
    unregister?.();
    unregister = undefined;
    if (trapped) owned.__destroy_into_raw();
    else owned.delete();
  };
  unregister = onUnload(release);
  function fiberedBarcode(line: SliceLine): FiberedBarcode;
  function fiberedBarcode(lines: readonly SliceLine[]): FiberedBarcode[];
  function fiberedBarcode(lines: SliceLine | readonly SliceLine[]): FiberedBarcode | FiberedBarcode[] {
    if (raw === null) throw new Error('augmented arrangement has been disposed');
    const { many, flat, angles } = linesOf(lines);
    return call(() => barcodesOf(raw!.barcodes(flat, angles), many));
  }
  return Object.freeze({
    anchors,
    cells: stats[2]!,
    templates: stats[3]!,
    get disposed() {
      return raw === null;
    },
    fiberedBarcode,
    dispose: () => release(false)
  });
}
