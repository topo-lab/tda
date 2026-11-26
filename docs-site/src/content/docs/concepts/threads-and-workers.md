---
title: Threads and workers
description: One module instance per thread, synchronous calls, results that cross postMessage, and what unload does.
---

## One module per thread

The WebAssembly module is single-threaded: its memory is not shared, it starts no threads, and no shared-memory or atomics build is supported. Benchmarks hold it, like the packages it is compared with, to one numerical thread. Every function call is synchronous and runs on the thread that makes it.

A loaded module belongs to the thread (the page, a Web Worker, a Node worker thread) whose `load()` instantiated it. Call `await load()` once in each thread that computes; until it resolves, the functions that need the module throw `Error('@topolab/tda is not loaded: await load() first')`. `pointCloud`, `materialize`, `flatten`, `insertOp` and `removeOp` are plain TypeScript and need no module.

`load()` writes nothing to `globalThis`. Each `load()` instantiates the module with a glue instance of its own, so a module object dropped by `unload()` keeps working for whoever still holds it, and two loads never instantiate at once: a new load waits for the previous one to settle.

## Long calls belong in a worker

Because a call is synchronous, a long computation on the main thread freezes the page until it returns. Run large calls in a Web Worker so the page stays responsive. A worker keeps the page responsive; it does not increase the memory available to WebAssembly, and a module in a second worker has a memory of its own.

The example on [Getting started](/getting-started/#in-a-web-worker) loads the module once in a worker and posts each diagram back. It awaits `load()` inside the `try`, so a load that fails (a blocked fetch, a Content Security Policy without `wasm-unsafe-eval`) is posted back as an error instead of leaving the page waiting.

## Results cross threads whole

Every result is a plain object of typed arrays, numbers, strings, booleans and arrays of them, with no methods and no memory inside WebAssembly: a copy made when the call returns. Results survive `postMessage` and `structuredClone` whole, and stay valid after `unload()`.

The one exception is the handle of the experimental [`prepareComplex`](/guides/prepared-complexes/): it belongs to the module instance of its thread and cannot be transferred or cloned. Another worker prepares its own snapshot. The diagrams the handle returns are independent copies and can be sent through `postMessage`.

## The ladder module

`@topolab/tda/ladder` is a WebAssembly module of its own (`@topolab/tda/ladder.wasm`), loaded apart from the root's, with its own `load`, `unload`, `isLoaded` and `version`. A thread that uses both loads both. See [Commutative ladders](/guides/commutative-ladders/).

## `unload()`

`unload()` drops the module, so that its memory, which WebAssembly never shrinks, can be reclaimed once nothing else refers to it. Results already returned are copies and stay valid. The functions that need the module throw until `load()` is called again, and a load in progress rejects. `unload()` disposes every outstanding prepared-complex handle, and a later `load()` does not revive them. `isLoaded()` says whether a load has resolved and no `unload()` followed.

After a [`TOO_LARGE`](/concepts/limits-errors-memory/#too_large-the-input-does-not-fit) error the instance is replaced on the same thread before the error is thrown, so the next call needs no `load()`.
