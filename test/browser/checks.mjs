/**
 * The calls every environment runs against the packed package: Node records
 * the reference, then each browser page (direct ES modules, and the output
 * of Vite, esbuild and webpack) runs the same code and the runner compares
 * the results exactly (encode.mjs).
 *
 * `runChecks(tda, experimental, ladder, env)` returns
 *  - exact:  results the environment must reproduce bit for bit,
 *  - flags:  yes/no facts that must be true in every environment,
 *  - extra:  environment-specific facts (reported, not compared).
 * env: { name, wasmUrl() the URL or file URL of tda.wasm, fetchBytes() the
 * bytes of tda.wasm, ladderBytes(), missingUrl a URL that does not exist,
 * isMissing(error) whether a rejection is that URL's, requests: whether
 * `Request` objects can be given a wasmUrl() }.
 */
import { encode } from './encode.mjs';
import { highAddresses, largeWorkload } from './memory-4gib.mjs';
// A real wasm instance with a 64 MiB maximum, no simulated JS error.
function smallMemory(bytes, pages = 1024) {
  const read = (a, at) => { let n=0, shift=0, b; do { b=a[at++]; n+=(b&127)*2**shift; shift+=7; } while(b&128); return [n,at]; };
  const leb = (n) => { const a=[]; do { const b=n%128; n=Math.floor(n/128); a.push(b|(n?128:0)); } while(n); return a; };
  const out=[...bytes.subarray(0,8)]; let at=8, found=false;
  while(at<bytes.length) {
    const id=bytes[at++]; let size; [size,at]=read(bytes,at); const end=at+size;
    let section=bytes.subarray(at,end);
    if(id===5) {
      let count,flags,min,oldMax; [count,at]=read(bytes,at); [flags,at]=read(bytes,at); [min,at]=read(bytes,at);
      if(flags&1) [oldMax,at]=read(bytes,at);
      if(count!==1 || min>pages || flags>1 || at!==end) throw new Error('unexpected memory section');
      section=Uint8Array.from([...leb(count),1,...leb(min),...leb(pages)]); found=true;
    }
    out.push(id,...leb(section.length));
    for(const b of section) out.push(b);
    at=end;
  }
  if(!found) throw new Error('no wasm memory section');
  const name = new TextEncoder().encode('topolab.memory-limit');
  const payload = [...leb(name.length), ...name, ...new TextEncoder().encode(String(pages*65536))];
  out.push(0,...leb(payload.length),...payload);
  return Uint8Array.from(out);
}


/** A deterministic cloud: a 32-bit LCG, exact in doubles. */
function lcg(seed) {
  let s = seed >>> 0;
  return () => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return s / 4294967296;
  };
}
function cloud(n, d, seed) {
  const r = lcg(seed);
  const coords = new Float64Array(n * d);
  for (let i = 0; i < coords.length; i++) coords[i] = r();
  return { coords, d };
}

const SQUARE = [[0, 0], [1, 0], [1, 1], [0, 1]];
const CUBE = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, 0, 1], [0, 1, 1], [1, 1, 1.2]];
const HOLLOW = { n: 2, simplices: [[0], [1], [2], [0, 1], [1, 2], [0, 2], [0, 1, 2]], lower: [1, 1, 1, 1, 1, 1, 0], upper: [1, 1, 1, 1, 1, 1, 2] };
const IMAGE = { values: Float64Array.from([100, 100, 100, 100, 100, 100, 0, 0, 0, 100, 100, 0, 100, 0, 100, 100, 0, 0, 0, 100, 100, 100, 100, 100, 100]), shape: [5, 5] };

/** The error a call throws (or a marker when it does not throw), encoded. */
function thrown(f) {
  try { f(); } catch (e) { return e; }
  return null;
}
async function rejected(p) {
  try { await p; } catch (e) { return e; }
  return null;
}

/** The calls that need the module, as one record. */
function compute(tda, experimental) {
  const rips = tda.ripsPersistence(tda.pointCloud(SQUARE));
  const ripsCloud = tda.ripsPersistence(cloud(40, 3, 7), { maxDim: 2 });
  const alphaCube = tda.alphaComplex(tda.pointCloud(CUBE));
  const alphaCubePh = tda.alphaPersistence(tda.pointCloud(CUBE));
  const alphaBig = tda.alphaPersistence(cloud(1500, 3, 12345));
  const cubical = tda.cubicalPersistence(IMAGE);
  const wasserstein = tda.diagramWasserstein([0, 1, 0, 2], [0, 1.5], { order: 2 });
  const bottleneck = tda.diagramBottleneck([0, 1, 0, 2], [0, 1.5]);
  const prepared = experimental.prepareComplex(alphaCube);
  const preparedPh = prepared.persistence();
  const preparedCut = prepared.persistence({ minPersistence: 0.1 });
  const size = prepared.size;
  prepared.dispose();
  const afterDispose = thrown(() => prepared.persistence());
  return { rips, ripsCloud, alphaCube, alphaCubePh, alphaBig, cubical, wasserstein, bottleneck, preparedPh, preparedCut, size, afterDispose };
}

/** What the engine and the TypeScript layer refuse, and how. */
function refusals(tda) {
  const sq = tda.pointCloud(SQUARE);
  const engine = thrown(() => tda.persistence({ vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 0, -1] }));
  const ts = thrown(() => tda.ripsPersistence(sq, { maxDim: -1 }));
  const type = thrown(() => tda.ripsPersistence(sq, { maxDim: 'x' }));
  return {
    exact: { engine, ts, type },
    flags: {
      engineIsRangeError: engine instanceof RangeError && !(engine instanceof TypeError),
      engineMessageNamesNonMonotone: /not monotone/.test(engine?.message ?? ''),
      tsIsRangeError: ts instanceof RangeError,
      typeIsTypeError: type instanceof TypeError
    }
  };
}

export async function runChecks(tda, experimental, ladder, env) {
  const exact = {};
  const flags = {};
  const extra = { env: env.name };

  // 1. Before load.
  env.stage = '1';
  exact.beforeLoad = { isLoaded: tda.isLoaded(), versionError: thrown(() => tda.version()), callError: thrown(() => tda.ripsPersistence(tda.pointCloud(SQUARE))) };

  // 2. load() with no source: the file in Node, a fetch of the URL from new URL('./tda.wasm', import.meta.url) in a browser.
  env.stage = '2';
  const first = tda.load();
  flags.sharedWhileLoading = tda.load() === first;
  await first;
  exact.afterLoad = { isLoaded: tda.isLoaded(), version: tda.version() };
  flags.keptWhenLoaded = (await tda.load()) === undefined && tda.isLoaded();

  // 3. The calls.
  env.stage = '3';
  const a = compute(tda, experimental);
  exact.calls = a;
  const r = refusals(tda);
  exact.refusals = r.exact;
  Object.assign(flags, r.flags);

  // 4. unload() and load() again: nothing of the first module is needed, and the same bits come out.
  env.stage = '4';
  tda.unload();
  exact.afterUnload = { isLoaded: tda.isLoaded(), versionError: thrown(() => tda.version()), callError: thrown(() => tda.ripsPersistence(tda.pointCloud(SQUARE))) };
  await tda.load();
  const b = compute(tda, experimental);
  exact.reloaded = { isLoaded: tda.isLoaded(), version: tda.version() };
  flags.reloadEqualsFirst = JSON.stringify(encode(b)) === JSON.stringify(encode(a));
  // A result from the first module is a copy and survives unload().
  const kept = tda.ripsPersistence(tda.pointCloud(SQUARE));
  tda.unload();
  exact.keptAfterUnload = kept;
  // A load that unload() overtakes drops its instance.
  const overtaken = tda.load();
  tda.unload();
  const overtakenError = await rejected(overtaken);
  exact.overtaken = { error: overtakenError, isLoaded: tda.isLoaded() };

  // 5. Every kind of source.
  env.stage = '5';
  const bytes = await env.fetchBytes();
  const sources = {
    arrayBuffer: () => bytes.slice(0),
    uint8ArrayView: () => {
      const padded = new Uint8Array(bytes.byteLength + 16);
      padded.set(new Uint8Array(bytes), 8);
      return padded.subarray(8, 8 + bytes.byteLength);
    },
    compiledModule: () => WebAssembly.compile(bytes.slice(0)),
    responseWasm: () => new Response(bytes.slice(0), { headers: { 'Content-Type': 'application/wasm' } }),
    responseOctetStream: () => new Response(bytes.slice(0), { headers: { 'Content-Type': 'application/octet-stream' } }),
    promiseOfResponse: () => Promise.resolve(new Response(bytes.slice(0), { headers: { 'Content-Type': 'application/wasm' } })),
    promiseOfBytes: () => Promise.resolve(new Uint8Array(bytes.slice(0))),
    urlString: () => env.wasmUrl(),
    urlObject: () => new URL(env.wasmUrl())
  };
  if (env.requests) sources.request = () => new Request(env.wasmUrl());
  if (env.fetched) sources.fetchedResponse = () => fetch(env.wasmUrl());
  exact.sources = {};
  const envOnly = new Set(['request', 'fetchedResponse']);
  for (const [name, make] of Object.entries(sources)) {
    tda.unload();
    env.stage = `5 ${name}`;
    let source = make();
    await tda.load(source);
    const ph = tda.ripsPersistence(tda.pointCloud(SQUARE));
    const record = { isLoaded: tda.isLoaded(), version: tda.version(), ph };
    if (envOnly.has(name)) {
      // Sources only some environments have: the result must equal the bytes' result.
      flags.envSources ??= {};
      flags.envSources[name] = JSON.stringify(encode(record)) === JSON.stringify(encode(exact.sources.arrayBuffer));
    } else {
      exact.sources[name] = record;
    }
  }

  // 6. A wrong source rejects, is not kept, and a good load after it works.
  env.stage = '6';
  const bad = {
    garbageBytes: () => new Uint8Array([0, 1, 2, 3]),
    emptyBuffer: () => new ArrayBuffer(0),
    truncatedModule: () => new Uint8Array(bytes.slice(0, 200)),
    htmlResponse: () => new Response('<!doctype html><title>not wasm</title>', { headers: { 'Content-Type': 'text/html' } }),
    notASource: () => 42,
    plainObject: () => ({}),
    status500: () => new Response('no', { status: 500, statusText: 'Broken' }),
    missingUrl: () => env.missingUrl,
    rejectedPromise: () => Promise.reject(new RangeError('the source promise rejected'))
  };
  const expected = {
    garbageBytes: (e) => e instanceof WebAssembly.CompileError,
    emptyBuffer: (e) => e instanceof WebAssembly.CompileError,
    truncatedModule: (e) => e instanceof WebAssembly.CompileError,
    htmlResponse: (e) => e instanceof WebAssembly.CompileError,
    notASource: (e) => e instanceof TypeError && e.message === 'source must be a URL, a Request, a Response, the bytes or a WebAssembly.Module',
    plainObject: (e) => e instanceof TypeError && e.message === 'source must be a URL, a Request, a Response, the bytes or a WebAssembly.Module',
    status500: (e) => e instanceof Error && /^fetching the WebAssembly module failed: 500 /.test(e.message),
    missingUrl: (e) => e instanceof Error && env.isMissing(e),
    rejectedPromise: (e) => e instanceof RangeError && e.message === 'the source promise rejected'
  };
  flags.badSources = {};
  extra.badSourceErrors = {};
  for (const [name, make] of Object.entries(bad)) {
    tda.unload();
    env.stage = `6 ${name}`;
    const e = await rejected(tda.load(make()));
    flags.badSources[name] = e !== null && expected[name](e) && !tda.isLoaded();
    extra.badSourceErrors[name] = e === null ? null : `${e.name}: ${e.message}`;
  }
  // Failed loads were not kept: a plain load() now works and gives the first run's bits.
  await tda.load(bytes.slice(0));
  flags.loadsAfterFailures = JSON.stringify(encode(compute(tda, experimental))) === JSON.stringify(encode(a));
  tda.unload();

  // 7. The second module of the package (the commutative-ladder engine), by its own default URL.
  env.stage = '7';
  exact.ladderBefore = { isLoaded: ladder.isLoaded(), versionError: thrown(() => ladder.version()) };
  await ladder.load();
  const approx = ladder.intervalApproximation(HOLLOW, { dim: 1 });
  exact.ladder = {
    version: ladder.version(),
    approx,
    record: ladder.connectedPersistenceDiagram(approx, { title: 'browser test', provenance: 'test/browser/checks.mjs' })
  };
  ladder.unload();
  await ladder.load(await env.ladderBytes());
  exact.ladderFromBytes = { version: ladder.version(), approx: ladder.intervalApproximation(HOLLOW, { dim: 1 }) };
  ladder.unload();

  // retry_after_wrong_module: both modules compile, neither implements the API.
  const empty = Uint8Array.of(0,97,115,109,1,0,0,0);
  const memoryOnly = Uint8Array.of(...empty,5,3,1,0,1,7,10,1,6,109,101,109,111,114,121,2,0);
  for (const [name, api, good, version, probe] of [
    ['root', tda, bytes, exact.afterLoad.version,
      () => tda.ripsPersistence(tda.pointCloud([[0],[2]])).pairs[0][1] === 2],
    ['ladder', ladder, await env.ladderBytes(), exact.ladder.version,
      () => ladder.cl4Catalogue().indecomposables.length === 76]
  ]) {
    for (const [kind, bad] of Object.entries({empty, memoryOnly})) {
      const error = await rejected(api.load(bad));
      const refused = error instanceof TypeError && !api.isLoaded();
      await api.load(good);
      flags[`retry_after_wrong_module_${name}_${kind}`] = refused && api.isLoaded() && api.version() === version && probe();
      api.unload();
    }
  }

  // A real instance constrained to 64 MiB, followed by a small call with no load().
  env.stage = '8 memory capacity';
  await tda.load(smallMemory(new Uint8Array(bytes)));
  let capacity;
  try { tda.cubicalPersistence({values:new Float64Array(2048*2048),shape:[2048,2048]}); }
  catch (error) { capacity = error; }
  flags.capacityError = capacity instanceof RangeError && capacity.code === 'TOO_LARGE'
    && capacity.details.requestedBytes > 0 && capacity.details.limitBytes === 64*1024*1024
    && capacity.details.alignment > 0 && capacity.details.recoveryMilliseconds >= 0;
  flags.capacityPhase = capacity?.details.phase !== 'allocator' && /MiB requested/.test(capacity?.message);
  const fitShape = capacity?.details.estimatedInputShape;
  flags.capacityEstimate = capacity?.details.estimatedMaxInput > 0 && !!capacity?.details.estimateMethod
    && !!fitShape && !!tda.cubicalPersistence({values:new Float64Array(fitShape[0]*fitShape[1]),shape:fitShape});
  flags.capacityRecovery = tda.isLoaded() && tda.cubicalPersistence({values:Float64Array.of(0),shape:[1,1]}).pairs[0].length === 2;
  extra.capacityError = capacity ? {message:capacity.message,details:capacity.details} : null;
  tda.unload();

  if (env.memory4gib) {
    if (env.memoryGrowthRefusal) {
      env.stage = '9 iOS capacity-benchmark workload expansion refusal and recovery';
      extra.memory4gib = await largeWorkload(tda, true);
      flags.memory4gib = extra.memory4gib.recovered;
    } else {
    env.stage = '9 unsigned high addresses and full-limit recovery';
    extra.memory4gib = await highAddresses(bytes, await env.fetchGlue());
    flags.memory4gib = extra.memory4gib.recovered;
    env.stage = '10 capacity-benchmark alpha-3d at 1048576 points';
    exact.memory4gibWorkload = await largeWorkload(tda);
    }
  }

  const encoded = {};
  for (const [k, v] of Object.entries(exact)) encoded[k] = encode(v);
  return { exact: encoded, flags, extra };
}
