# Prepared-complex API investigation

Investigated by Codex as an isolated local prototype from 2026-10-13
(prototype commit `8f64e8f5`, measured build). Landed on 2026-10-15 as the
experimental entry point `@topolab/tda-wasm/experimental`, exporting
`prepareComplex` and the type `PreparedComplex` only; the root entry point's
exports and behaviour are unchanged. The engine code (`src/prepared.ts`, the
`PreparedComplex` class in historical `src/persistent_cohomology.cpp`) is the
prototype's; landing added the entry point, documentation, the export and
refusal tests and a browser page under a content security policy
(`examples/web/prepared.html`, `cypress/e2e/demos.cy.js`).

## Proposed behavior

`prepareComplex(complex)` validates and snapshots the caller's CSR arrays, then
prepares the canonical order and boundary indices once. The returned local
handle provides `persistence({ coeff, minPersistence })`, `dispose()`, and
read-only `size`, `scale`, and `disposed` properties. It reuses the existing
Rust reducer and preserves diagram arrays exactly, including their order.

The implementation is in `src/prepared.ts`, exported from
`src/experimental.ts`:

```js
import { load } from '@topolab/tda-wasm';
import { prepareComplex } from '@topolab/tda-wasm/experimental';

await load();
const prepared = prepareComplex(complex);
try {
  const mod2 = prepared.persistence({ coeff: 2 });
  const mod3 = prepared.persistence({ coeff: 3 });
  const longerBars = prepared.persistence({ minPersistence: 0.1 });
} finally {
  prepared.dispose();
}
```

Ownership is explicit:

- Changing the original arrays after construction cannot change the snapshot.
  Changed topology or filtration requires a new handle.
- Every diagram is an independent copy and remains valid after disposal or
  unload. Diagrams can be sent through `postMessage`.
- The native handle stays in its worker/module; it cannot be transferred as a
  plain complex. A receiving worker should prepare its own snapshot.
- `dispose()` is idempotent. Queries on disposed handles throw `Error`.
- `unload()` disposes every outstanding handle; loading a new instance never
  revives an old one. Explicit disposal remains important: undisposed handles
  are retained by the cleanup registry until unload.
- Native allocations are freed by RAII, while WASM's linear-memory high-water
  allocation still persists until its module can be reclaimed.

Ordinary `persistence(complex)` remains stateless. There is no hidden cache of
mutable caller objects, no saved diagram result, and no change to validation,
field arithmetic or tolerances. The retained data is the validated complex,
its canonical order and facets; each query still performs reduction.

## Verification

At the prototype (Codex, 2026-10-14): the full Node 24 suite passed 2,158 tests with two deliberate skips. Seven new
integration checks cover input mutation, fields 2/3/11/65537/2147483647,
filtering, independent results, empty complexes, constructor/query refusals,
native owner counts after disposal/unload, a real worker, reload, and CSP with
JavaScript string code generation disabled. TypeScript and TypeDoc checks
passed. Astra independently reviewed ownership and exception cleanup.

## Quiet measurements

The final quiet run on 2026-10-14 used Node 24.4.0 on Apple M2 Ultra,
11 alternating rounds, and the existing persistence benchmark inputs. Three
consecutive samples of the one-minute host load had to be below 6 before
starting, and every monitored sample during the accepted run remained below
6 (2.980–3.200). Ordinary and prepared diagrams agreed exactly. Each timed
query performs reduction with the default coefficient 2 and no filtering;
there is no diagram cache.

| Input | Ordinary query | Prepare + query + dispose | Reused query | Reuse speedup |
| --- | ---: | ---: | ---: | ---: |
| 10 points / 219 cells | 32.430 us | 34.117 us | 8.520 us | 3.806x |
| 200 points / 59,660 cells | 9.356 ms | 9.401 ms | 2.167 ms | 4.318x |

Preparation plus disposal alone cost 24.890 us and 7.220 ms respectively.
This is a repeated-query optimization, not a claim that a single cold query
gets the reuse speedup. The cold one-query path is about the same cost as
ordinary persistence. Complete workflows, including one preparation and final
disposal, confirm amortization from two queries on these inputs:

| Input | Queries | Ordinary total | Prepared total | Workflow speedup |
| --- | ---: | ---: | ---: | ---: |
| 219 cells | 2 | 64.669 us | 42.594 us | 1.518x |
| 219 cells | 5 | 161.495 us | 67.437 us | 2.395x |
| 59,660 cells | 2 | 18.814 ms | 11.690 ms | 1.609x |
| 59,660 cells | 5 | 47.203 ms | 18.079 ms | 2.611x |

The first accepted quiet run is retained separately in the evidence directory;
it found the same qualitative reuse benefit. Final results are in its
`final-20261014/` subdirectory. The measured WASM corresponds to implementation
commit `8f64e8f5`, SHA256
`4355c98b65809e400648e8e4235e4e54d40cabebd71c269cc8e8b6a1d72f377d`.

The source benchmark is `benchmarks/prepared.mjs`. Raw timing rounds, input
hashes and quiet-gate observations are in the workspace directory
`_scratch/performance-followup-20261013/`. These are measurements of one
machine and these complexes, not every public function or all runtimes.

## Recommendation and outcome

Codex's recommendation: land it only as an explicitly experimental entry
point that keeps the ordinary package's plain-data interface, with an agreed
export/type contract and browser consumer coverage. That is how it landed on
2026-10-15: `@topolab/tda-wasm/experimental` (pinned by
`test/exports.test.mjs`), the contract above in the TypeDoc of
`src/prepared.ts`, and a browser page that loads the entry point with
`eval` refused.
