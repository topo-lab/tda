/**
 * Complex handles must be disposable with `using` in every engine we ship to,
 * not only where the engine defines Symbol.dispose.
 *
 * Ways this can fail (written before the fix):
 * F1. The engine has no Symbol.dispose (released Safari and Safari on iOS,
 *     per MDN's compatibility data of 2026-10). Code that esbuild (and so
 *     Vite) or Babel compiled from `using` then looks the method up under
 *     Symbol.for("Symbol.dispose"); a handle with nothing under that key makes
 *     `using` throw "Object not disposable" and the complex is never freed.
 * F2. An app polyfills Symbol.dispose after this package has loaded (the
 *     TypeScript documentation's `Symbol.dispose ??= Symbol("Symbol.dispose")`
 *     in an entry module runs after that module's imports). Compiled `using`
 *     code then looks the method up under the new symbol, so handles created
 *     afterwards must carry it.
 * F3. Engines with a native Symbol.dispose: `using` keeps working.
 * F4. Every key reaches the same idempotent dispose.
 * F5. The extra keys change nothing that enumerates a handle.
 *
 * Node's Symbol.dispose cannot be removed or replaced (it is non-configurable,
 * even with --no-js-explicit-resource-management), so engines without it, or
 * with a late polyfill, are simulated by swapping the global `Symbol` for a
 * stand-in during one call: compiled `using` code and this package both read
 * the global at call time.
 */
import { test, describe, before } from 'node:test';
import assert from 'node:assert/strict';
import ts from 'typescript';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';
import { ComplexHandle } from '../dist/flat_abi.js';
import { disposeKeys } from '../dist/dispose_keys.js';

const REGISTRY = Symbol.for('Symbol.dispose');
const POINTS = new Float64Array([0, 0, 1, 0, 0, 1, 1, 1, 0.5, 0.5]);

/** Run `fn` while the global Symbol reports `dispose` as `value`. The proxy
 * wraps a blank function, not Symbol itself: a proxy must report the real
 * value of its target's non-configurable Symbol.dispose. */
function withSymbolDispose(value, fn) {
  const real = globalThis.Symbol;
  globalThis.Symbol = new Proxy(() => {}, {
    get: (_, key) => (key === 'dispose' ? value : real[key]),
    has: (_, key) => (key === 'dispose' ? value !== undefined : key in real),
    apply: (_, __, args) => real(...args)
  });
  try {
    return fn();
  } finally {
    globalThis.Symbol = real;
  }
}

/** `{ using h = make(); }` as esbuild 0.28 compiles it for Safari: its
 * __knownSymbol reads Symbol.dispose at call time and falls back to
 * Symbol.for("Symbol.dispose"); Babel's _usingCtx does the same. */
function usingAsEsbuild(make) {
  const handle = make();
  const dispose = handle[Symbol.dispose ?? Symbol.for('Symbol.dispose')];
  if (typeof dispose !== 'function') throw new TypeError('Object not disposable');
  dispose.call(handle);
}

/** `{ using h = make(); }` as TypeScript compiles it (target ES2022): the
 * emitted helper reads Symbol.dispose at call time and throws when it is
 * missing, so TypeScript output needs Symbol.dispose or a polyfill (F2). */
const typescriptOutput = ts.transpileModule(
  'export function run(make: () => object): void { { using h = make(); } }',
  { compilerOptions: { target: ts.ScriptTarget.ES2022, module: ts.ModuleKind.CommonJS } }
).outputText;
const usingAsTypeScript = (() => {
  const module = { exports: {} };
  new Function('module', 'exports', typescriptOutput)(module, module.exports);
  return module.exports.run;
})();

/** `{ using h = make(); }` run natively, where this Node parses `using`
 * (Node 24; Node 22, also in CI, does not, and F3 then relies on the TypeScript
 * output alone). */
const usingNatively = (() => {
  try {
    return new Function('make', '{ using h = make(); }');
  } catch {
    return null;
  }
})();

describe('complex handles: `using` in every engine', () => {
  let g;
  const make = () => g.buildRipsComplexHandle(POINTS, 2, 2, 2);
  before(async () => {
    g = new GudhiPersistentCohomology();
    await g.initialize();
  });

  test('F1: without Symbol.dispose, esbuild and Babel output frees the complex', () => {
    assert.deepEqual(disposeKeys({ for: (key) => Symbol.for(key) }), [REGISTRY]);
    const live = g.complexHandleCount();
    withSymbolDispose(undefined, () => usingAsEsbuild(make));
    assert.equal(g.complexHandleCount(), live);
  });

  test('F2: with Symbol.dispose polyfilled after load, compiled `using` frees the complex', () => {
    const late = Symbol('Symbol.dispose');
    assert.deepEqual(disposeKeys({ dispose: late, for: (key) => Symbol.for(key) }), [REGISTRY, late]);
    const live = g.complexHandleCount();
    try {
      withSymbolDispose(late, () => usingAsTypeScript(make));
      assert.equal(g.complexHandleCount(), live, 'TypeScript output');
      withSymbolDispose(late, () => usingAsEsbuild(make));
      assert.equal(g.complexHandleCount(), live, 'esbuild output');
    } finally {
      delete ComplexHandle.prototype[late];
    }
  });

  test('F3: with a native Symbol.dispose, compiled and native `using` free the complex', (t) => {
    assert.match(typescriptOutput, /__addDisposableResource/, 'TypeScript kept `using` as is');
    const live = g.complexHandleCount();
    usingAsTypeScript(make);
    assert.equal(g.complexHandleCount(), live, 'TypeScript output');
    usingAsEsbuild(make);
    assert.equal(g.complexHandleCount(), live, 'esbuild output');
    if (usingNatively) {
      usingNatively(make);
      assert.equal(g.complexHandleCount(), live, 'native `using`');
    } else {
      t.diagnostic(`Node ${process.version} does not parse \`using\`; native case not run`);
    }
  });

  test('F4: every key reaches the same idempotent dispose', () => {
    const live = g.complexHandleCount();
    const handle = make();
    assert.equal(handle[REGISTRY], handle[Symbol.dispose]);
    handle[REGISTRY]();
    handle[Symbol.dispose]();
    handle.dispose();
    assert.equal(handle.disposed, true);
    assert.equal(g.complexHandleCount(), live);
  });

  test('F5: the keys add nothing enumerable', () => {
    const handle = make();
    assert.deepEqual(Object.getOwnPropertySymbols(handle), [], 'keys belong on the prototype');
    for (const key of [REGISTRY, Symbol.dispose]) {
      assert.equal(Object.getOwnPropertyDescriptor(ComplexHandle.prototype, key).enumerable, false);
    }
    assert.equal(Object.keys(handle).some((key) => /dispose/i.test(key)), false);
    handle.dispose();
  });
});
