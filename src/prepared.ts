/** Experimental local prototype; intentionally absent from the package exports. */
import {call, module, onUnload} from './load.js';
import {coeff as checkCoeff, minPersistence as checkMinPersistence, options} from './check.js';
import {complexArgs} from './persistence.js';
import type {PersistenceOptions} from './persistence.js';
import {diagramOf} from './diagram_of.js';
import type {ComplexLike, Diagram, Scale} from './types.js';

/** An immutable native snapshot. Dispose explicitly; unload invalidates it. */
export interface PreparedComplex {
  readonly size: number;
  readonly scale: Scale;
  readonly disposed: boolean;
  persistence(opts?: PersistenceOptions): Diagram;
  dispose(): void;
}

/**
 * Validate, copy and prepare a complex once. Later mutation of input arrays
 * cannot affect the snapshot. Query results are independent plain diagrams.
 * The handle itself is local to its loaded WASM instance and is not cloneable.
 */
export function prepareComplex(complex: ComplexLike): PreparedComplex {
  module();
  const c = complexArgs(complex, 'complex');
  const {top, scale} = c;
  // Native state is private to this closure; no exposed numeric pointer can
  // be forged or reused after its module is unloaded.
  let raw = call((m) => new m.PreparedComplex(c.vertices, c.offsets, c.filtrations));
  let unregister: (() => void) | undefined;
  const dispose = () => {
    if (raw === null) return;
    raw.delete();
    raw = null;
    unregister?.();
    unregister = undefined;
  };
  unregister = onUnload(dispose);
  return Object.freeze({
    size: c.filtrations.length,
    scale,
    get disposed() { return raw === null; },
    persistence(opts?: PersistenceOptions): Diagram {
      if (raw === null) throw new Error('prepared complex has been disposed');
      const o = options<PersistenceOptions>(opts, 'opts');
      const coeff = checkCoeff(o.coeff);
      const minPersistence = checkMinPersistence(o.minPersistence);
      return call(() => diagramOf(raw.persistence(coeff), top, scale, coeff, minPersistence));
    },
    dispose
  });
}
