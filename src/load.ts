/**
 * Loading and unloading the WebAssembly module, and the bridge every
 * function calls it through (internal).
 */
// @ts-ignore - the module's glue (wasm-bindgen --target web), built with the module
import { __tda_create } from '../dist/pkg/tda_wasm.js';
import { compileSource } from './source.js';
import type { LoadSource } from './source.js';

export type { LoadSource };

/** The module's exports: called through {@link call}. */
// eslint-disable-next-line @typescript-eslint/no-explicit-any
type Engine = any;

/** The load in progress or done, `null` when none is. */
let ready: Promise<void> | null = null;
/** Only needed to share identical sources while a load is pending. */
let readySource: LoadSource | undefined;
/** Settles when the last load started has settled: a new load waits for it, so two never instantiate at once. */
let settled: Promise<unknown> = Promise.resolve();
/** The loaded module, `undefined` when none is. */
let engine: Engine | undefined;
/** The loaded module's `version()`, read once at load (a string costs a UTF-8 decode per call). */
let engineVersion = '';
/** Incremented by every `unload()`, so a load it overtook drops its instance instead of keeping it. */
let generation = 0;
/**
 * Owners of experimental native handles; ordinary calls retain no state. A
 * cleanup gets `trapped = true` when the instance trapped: it must then
 * drop its handle without calling into the instance.
 */
type Cleanup = (trapped: boolean) => void;
const unloadCleanups = new Set<Cleanup>();

/** @internal Register a native owner's cleanup, returning its unregister function. */
export function onUnload(cleanup: Cleanup): () => void {
  unloadCleanups.add(cleanup);
  return () => { unloadCleanups.delete(cleanup); };
}

/**
 * Instantiates `module` with a glue instance of its own (`__tda_create`, a
 * factory around wasm-bindgen's glue), so the glue
 * reads no global (`fetch`, `Response`, `Request`) and every load has its own
 * module object; a failure rejects the load.
 */
async function instantiate(module: WebAssembly.Module): Promise<Engine> {
  const glue = __tda_create();
  const instance = await WebAssembly.instantiate(module, glue.imports());
  glue.finalize(instance, module);
  glue.exports.__oom_on_recover(() => {
    const cleanups = [...unloadCleanups];
    unloadCleanups.clear();
    for (const cleanup of cleanups) {
      try { cleanup(true); } catch { /* Recovery must invalidate every owner. */ }
    }
  });
  return glue.exports;
}

/**
 * Load the module. Without `source` it is read from `tda.wasm` next to the
 * package's code (`@topolab/tda/tda.wasm`): from the file in Node, by
 * `fetch` in a browser, where bundlers that understand
 * `new URL(…, import.meta.url)` resolve it. Nothing is written to
 * `globalThis`.
 *
 * Once the module is loaded, `load` returns the same resolved promise and
 * ignores `source`. While a load is in progress, a call with the same
 * `source` (the same value, or none both times) shares that load and its
 * outcome. A call with another `source` waits for the load in progress: if
 * it succeeds, the call resolves too, without using its own `source` (the
 * module is loaded once); if it fails, the call does not share that failure
 * but loads from its own `source`. Two loads never instantiate at once. A
 * failed load is not kept, so a later call can retry with a corrected
 * source; {@link unload} rejects every load in progress.
 */
export function load(source?: LoadSource): Promise<void> {
  if (ready && engine === undefined && !Object.is(source, readySource)) {
    const mine = generation;
    const overtaken = () => new Error('@topolab/tda: unload() was called while load() was in progress');
    return ready.then(
      () => {
        if (mine !== generation) throw overtaken();
      },
      () => {
        if (mine !== generation) throw overtaken();
        return load(source);
      }
    );
  }
  if (!ready) {
    readySource = source;
    const mine = generation;
    const p = settled
      .then(() =>
        compileSource(source, () => new URL('./tda.wasm', import.meta.url), {
          exports: ['version', 'persistenceFlat', '__oom_record'],
          file: 'tda.wasm',
          pkg: '@topolab/tda'
        })
      )
      .then(instantiate)
      .then(
        (m: Engine) => {
          if (mine !== generation) {
            // unload() ran while this load was in flight: it wins
            throw new Error('@topolab/tda: unload() was called while load() was in progress');
          }
          readySource = undefined;
          engine = m;
          engineVersion = m.version() as string;
        },
        (e: unknown) => {
          if (mine === generation) {
            readySource = undefined;
            ready = null;
          }
          throw e;
        }
      );
    ready = p;
    settled = p.catch(() => undefined);
  }
  return ready;
}

/**
 * Drop the module, so that its memory (which wasm never shrinks) can be
 * reclaimed once nothing else refers to it. Results already returned are
 * copies and stay valid. Functions that need the module throw until
 * {@link load} is called again; a load in progress rejects.
 */
export function unload(): void {
  drop(false);
}

/**
 * Clears the loader's state first, so that nothing a cleanup does can leave
 * the module loaded, then runs every cleanup; after a trap the cleanups are
 * told not to call into the instance. Throws the first error a cleanup
 * threw, once all have run, unless the instance trapped (then the trap is
 * what the caller is told about).
 */
function drop(trapped: boolean): void {
  generation++;
  readySource = undefined;
  ready = null;
  engine = undefined;
  const cleanups = [...unloadCleanups];
  unloadCleanups.clear();
  let failed = false;
  let first: unknown;
  for (const cleanup of cleanups) {
    try {
      cleanup(trapped);
    } catch (error) {
      if (!failed) first = error;
      failed = true;
    }
  }
  if (failed && !trapped) throw first;
}

/** Whether the module is loaded (a {@link load} has resolved and no {@link unload} followed). */
export function isLoaded(): boolean {
  return engine !== undefined;
}

/** The package version the loaded module was built as (equal to the package's). */
export function version(): string {
  module();
  return engineVersion;
}

/** @internal The loaded module; throws when none is. */
export function module(): Engine {
  if (engine === undefined) throw new Error('@topolab/tda is not loaded: await load() first');
  return engine;
}

/** An engine message's leading routine name (`cech_complex: `), after an optional `invalid input: ` or `input too large: `. */
const ROUTINE = /^((?:invalid input|input too large): )?[a-z][a-z0-9]*(?:_[a-z0-9]+)+: /;

/**
 * @internal Run `f` on the module for the API function `fn`. Every engine
 * export handles traps and recovery in its generated glue; an engine
 * refusal reaches the caller as the very error the module threw, its
 * message naming `fn` where the engine names the Rust routine that refused.
 */
export function call<T>(fn: string, f: (m: Engine) => T): T;
/** @internal Run `f` on the module, its errors as the module threw them. */
export function call<T>(f: (m: Engine) => T): T;
export function call<T>(a: string | ((m: Engine) => T), b?: (m: Engine) => T): T {
  if (typeof a !== 'string') return a(module());
  const m = module();
  try {
    return b!(m);
  } catch (e) {
    // Keep the estimate and remedy from the filtering routine. Only the
    // public name changes when the pair buffer cannot be copied.
    if (e instanceof RangeError && (e as { code?: unknown }).code === 'TOO_LARGE') {
      const details = (e as RangeError & { details: { function: string } }).details;
      if (details.function === 'longPairs') {
        details.function = a;
        e.message = e.message.replace(/^longPairs:/, a + ':');
      }
    }
    if (e instanceof Error && (e as { code?: unknown }).code === undefined && ROUTINE.test(e.message)) {
      e.message = e.message.replace(ROUTINE, (_, head: string | undefined) => `${head ?? ''}${a}: `);
    }
    throw e;
  }
}
