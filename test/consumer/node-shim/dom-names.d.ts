/**
 * KNOWN DEFECT, pinned by run.mjs: the shipped `LoadSource` (dist/source.d.ts)
 * names `RequestInfo`, `BufferSource` and `WebAssembly.Module`, which only
 * TypeScript's DOM lib declares (@types/node declares none of the three), so a
 * Node project with `lib: ["ES2022"]` and skipLibCheck off cannot compile
 * against the package. This is what such a user has to add today. The runner
 * checks that the package still fails without it; when `LoadSource` stops
 * needing the DOM lib, that check fails: delete this file and its use.
 */
type RequestInfo = Request | string;
type BufferSource = ArrayBufferView | ArrayBuffer;
declare namespace WebAssembly {
  interface Module {}
}
