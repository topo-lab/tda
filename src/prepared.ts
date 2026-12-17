/**
 * Prepared complexes: a native snapshot of a complex that answers repeated
 * persistence queries. Exported only from `@topolab/tda/experimental`.
 */
import { call, module, onUnload } from './load.js';
import { coeff as checkCoeff, minPersistence as checkMinPersistence, options } from './check.js';
import { complexArgs, PERSISTENCE_KEYS } from './persistence.js';
import type { PersistenceOptions } from './persistence.js';
import { diagramOf } from './diagram_of.js';
import type { ComplexLike, Diagram, Scale } from './types.js';

/**
 * A validated, reusable copy of a filtered complex for repeated persistence queries. Each query reruns the reduction. See [7](https://topolab.ai/tda/docs/references/#canova-et-al), Definition 1.4.
 * {@link prepareComplex} validates and copies the complex once
 * (canonical simplex order and boundary indices held in the module's memory),
 * answering {@link PreparedComplex.persistence} without repeating that work.
 * The object is frozen.
 */
export interface PreparedComplex {
  /** The number of simplices of the snapshot. */
  readonly size: number;
  /** The scale of the snapshot's values, copied from the input (`'value'` when it had none). */
  readonly scale: Scale;
  /** `true` once {@link PreparedComplex.dispose} or `unload()` has released the native snapshot. */
  readonly disposed: boolean;
  /**
   * The persistence diagram of the snapshot: the same arrays, in the same
   * order, as `persistence(complex, opts)` of the complex as it was when it
   * was prepared. Every call runs the reduction; no diagram is cached. The
   * result is a plain copy that owns no wasm memory: it stays valid after
   * disposal and after `unload()`, and survives `postMessage`. Throws an
   * `Error` once the handle is disposed; a bad option throws as
   * `persistence` does (`TypeError` or `RangeError`).
   */
  persistence(opts?: PersistenceOptions): Diagram;
  /**
   * Releases the native snapshot. Idempotent: a second call does nothing.
   * Call it when done; until then the handle is held by the module's
   * cleanup list, so dropping the last reference does not free it before
   * `unload()`.
   */
  dispose(): void;
}

/**
 * **Experimental.** Validate, copy and prepare `complex` once, for repeated
 * persistence queries (other fields, other `minPersistence` cutoffs). The
 * checks are those of `persistence`: a complex that `persistence` refuses,
 * `prepareComplex` refuses with the same error, and no handle is created.
 *
 * Ownership:
 * - The snapshot is a copy: changing the input arrays afterwards does not
 *   change it. A changed topology or filtration needs a new handle.
 * - Every diagram is an independent copy and remains valid after disposal
 *   or `unload()`; diagrams can be sent through `postMessage`.
 * - The handle belongs to the module instance (one per thread) that made it
 *   and cannot be transferred or cloned. Another worker prepares its own
 *   snapshot from the plain complex.
 * - `dispose()` is idempotent; `persistence` on a disposed handle throws an
 *   `Error`.
 * - `unload()` disposes every outstanding handle, and a later `load()` never
 *   revives one. So does a trap of the module (a call that runs out of
 *   memory), which replaces its instance. Undisposed handles stay allocated until `unload()`, so dispose
 *   each one explicitly.
 * - Native allocations are freed on disposal, but the wasm linear memory
 *   does not shrink: its high-water mark stays until the module is unloaded
 *   and collected.
 *
 * The ordinary `persistence(complex)` stays stateless; nothing here caches a
 * caller's object or a result.
 */
export function prepareComplex(complex: ComplexLike): PreparedComplex {
  module();
  const c = complexArgs(complex, 'complex');
  const { top, scale } = c;
  // The native object stays in this closure: no pointer is exposed that could
  // be forged or used after its module is unloaded.
  let raw = call('prepareComplex', (m) => new m.PreparedComplex(c.vertices, c.offsets, c.filtrations));
  let unregister: (() => void) | undefined;
  // After a trap the instance may be mid-operation (wasm-bindgen's borrow of
  // this handle never released): the handle is abandoned with the instance
  // it belongs to, never freed in it. `__destroy_into_raw()` (wasm-bindgen's
  // generated class, JavaScript only) zeroes the object's pointer and
  // unregisters its finalizer, which would otherwise call into the trapped
  // instance on a later garbage collection.
  const release = (trapped: boolean) => {
    if (raw === null) return;
    const owned = raw;
    raw = null;
    unregister?.();
    unregister = undefined;
    if (trapped) owned.__destroy_into_raw();
    else owned.delete();
  };
  const dispose = () => release(false);
  unregister = onUnload(release);
  return Object.freeze({
    size: c.filtrations.length,
    scale,
    get disposed() {
      return raw === null;
    },
    persistence(opts?: PersistenceOptions): Diagram {
      if (raw === null) throw new Error('prepared complex has been disposed');
      const o = options<PersistenceOptions>(opts, 'PreparedComplex.persistence', PERSISTENCE_KEYS);
      const coeff = checkCoeff(o.coeff);
      const minPersistence = checkMinPersistence(o.minPersistence);
      return call('prepareComplex', () => diagramOf(raw!.persistence(coeff), top, scale, coeff, minPersistence, 'PreparedComplex.persistence'));
    },
    dispose
  });
}
