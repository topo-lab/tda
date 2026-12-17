// Opt-in large-memory acceptance checks. No test hook is shipped in the glue.
const GiB = 1024 ** 3;
const check = (value, message) => { if (!value) throw new Error(message); };

async function factory(bytes, source) {
  // Expose every generated view/copy helper in this test's private factory.
  const names = [...source.matchAll(/^function (getArray\w+FromWasm0|passArray\w+ToWasm0|getStringFromWasm0)\(/gm)].map(m => m[1]);
  check(names.length >= 7, 'generated view helper inventory changed');
  check(source.includes('imports: __wbg_get_imports,'), 'factory shape changed');
  const instrumented = source.replace('imports: __wbg_get_imports,', `testHelpers: { ${names.join(',')} }, imports: __wbg_get_imports,`);
  const url = 'data:text/javascript;charset=utf-8,' + encodeURIComponent(instrumented);
  const { __tda_create } = await import(/* webpackIgnore: true */ /* @vite-ignore */ url);
  const glue = __tda_create();
  const compiled = await WebAssembly.compile(bytes);
  const instance = new WebAssembly.Instance(compiled, glue.imports());
  glue.finalize(instance, compiled);
  const memory = instance.exports.memory;
  const helpers = glue.testHelpers;
  return { __tda_create, compiled, memory, helpers, names };
}

export function copyType(name) {
  const kind = /^passArray(\w+)ToWasm0$/.exec(name)?.[1];
  const Type = { 8: Uint8Array, 32: Uint32Array, F32: Float32Array, F64: Float64Array }[kind];
  check(Type?.BYTES_PER_ELEMENT, `unreviewed copy ${name}`);
  return Type;
}

function checkCopies({ memory, helpers, names }, pointer) {
  const checked = [];
  for (const name of names.filter(n => n.startsWith('passArray'))) {
    const Type = copyType(name);
    const input = Type.of(13, 29);
    const bytes = new Uint8Array(memory.buffer, pointer - 1, input.byteLength + 2);
    bytes.fill(0xa5);
    const returned = helpers[name](input, (size, alignment) => {
      check(size === input.byteLength && alignment === Type.BYTES_PER_ELEMENT, `${name}: allocation ${size}, alignment ${alignment}`);
      return pointer | 0;
    });
    check(returned === pointer, `${name}: malloc pointer is signed`);
    check(bytes[0] === 0xa5 && bytes.at(-1) === 0xa5, `${name}: overwritten sentinel`);
    check(new Type(memory.buffer, pointer, 2).every((v, i) => v === input[i]), `${name}: copy failed`);
    checked.push(name);
  }
  check(checked.length > 0, 'no generated copies');
  return checked;
}

export async function copyHelperWidths(bytes, source) {
  const state = await factory(bytes, source);
  const pointer = state.memory.buffer.byteLength;
  state.memory.grow(1);
  return checkCopies(state, pointer + 8);
}

export async function highAddresses(bytes, source) {
  const state = await factory(bytes, source);
  const { __tda_create, compiled, memory, helpers, names } = state;
  // Cache views before expansion; the same helpers must refresh detached views.
  for (const name of names.filter(n => n.startsWith('getArray'))) helpers[name](0, 1);
  memory.grow(65536 - memory.buffer.byteLength / 65536);
  check(memory.buffer.byteLength === 4 * GiB, 'memory did not reach 4 GiB');
  const kinds = { F64: Float64Array, F32: Float32Array, I32: Int32Array, U32: Uint32Array, U8: Uint8Array };
  const checked = [];
  for (const name of names.filter(n => n.startsWith('getArray'))) {
    const kind = /getArray(\w+)FromWasm0/.exec(name)[1];
    const Type = kinds[kind];
    check(Type, `unreviewed view ${kind}`);
    for (const pointer of [0x80001000, 0xfffffff0]) {
      const expected = kind === 'F64' || kind === 'F32' ? [1.25, -2.5] : kind === 'I32' ? [-7, 23] : [7, 23];
      const view = new Type(memory.buffer, pointer, 2);
      view.set(expected);
      const result = new Type(helpers[name](pointer | 0, 2));
      check(result.length === 2 && result.every((v, i) => v === expected[i]), `${name}: signed high pointer ${pointer}`);
      view.fill(0);
      check(result.every((v, i) => v === expected[i]), `${name}: result aliases wasm`);
    }
    checked.push(name);
  }
  checked.push(...checkCopies(state, 0x80002000));
  new Uint8Array(memory.buffer, 0x80003000, 3).set([97, 98, 99]);
  check(helpers.getStringFromWasm0(0x80003000 | 0, 3) === 'abc', 'string pointer is signed');
  // Use a fresh instance for allocator pressure: external memory.grow() pages
  // are not registered as free chunks in Rust's allocator.
  const allocatedGlue = __tda_create();
  const allocatedInstance = new WebAssembly.Instance(compiled, allocatedGlue.imports());
  allocatedGlue.finalize(allocatedInstance, compiled);
  const allocatedMemory = allocatedInstance.exports.memory;
  const held = [];
  while (true) {
    const ptr = allocatedInstance.exports.oom_reserve(64 * 1024 * 1024, 1) >>> 0;
    check(ptr > 0, 'could not reserve high-address allocator pressure');
    held.push(ptr);
    if (ptr > 2 * GiB) break;
  }
  const raw = allocatedGlue.exports;
  const result = raw.ripsPersistenceFlat(Float64Array.of(0, 0, 1, 0), 2, 1, Infinity, 2);
  check(result.length > 0, 'real high-address input/output call failed');
  const saved = Array.from(result);
  // Exhaust the 4 GiB allocator, then require the allocator diagnostics and recovery.
  for (const size of [64*1024*1024, 1048576, 65536, 1024, 16, 1]) while (allocatedInstance.exports.oom_reserve(size, 1)) {}
  let error;
  try { raw.version(); } catch (e) { error = e; }
  check(error instanceof RangeError && error.code === 'TOO_LARGE', 'missing TOO_LARGE at 4 GiB');
  check(error.details.limitBytes === 4 * GiB && error.details.memoryBytes === 4 * GiB, 'incorrect actual limit in OOM diagnostics');
  check(raw.version() && raw.__oom_status().memory !== allocatedMemory, 'next call did not recover');
  const fresh = raw.ripsPersistenceFlat(Float64Array.of(0, 0, 1, 0), 2, 1, Infinity, 2);
  for (const output of [result, fresh]) {
    check(output.length === saved.length && saved.every((x,i) => x === output[i]), 'Rips result changed after recovery');
  }
  return { bytes: 4 * GiB, checked, highPointer: held.at(-1), limitBytes: error.details.limitBytes, recovered: true };
}

export async function largeWorkload(tda, expectGrowthRefusal = false) {
  // The capacity benchmark: alpha-3d, case index 5, stream 0, exact splitmix64 input.
  const mask = (1n << 64n) - 1n;
  let state = 0x42C0A9AC17n ^ 80n;
  const n = 1048576;
  const coords = new Float64Array(n * 3);
  for (let i = 0; i < coords.length; i++) {
    state = (state + 0x9E3779B97F4A7C15n) & mask;
    let z = state;
    z = ((z ^ (z >> 30n)) * 0xBF58476D1CE4E5B9n) & mask;
    z = ((z ^ (z >> 27n)) * 0x94D049BB133111EBn) & mask;
    coords[i] = Number(((z ^ (z >> 31n)) & mask) >> 11n) / 9007199254740992;
  }
  await tda.load();
  try {
    check(tda.ripsPersistence({coords:Float64Array.of(0,0,1,0),d:2}).pairs[0].length > 0, 'small call before large workload failed');
    let diagram;
    try { diagram = tda.alphaPersistence({ coords, d: 3 }); }
    catch (error) {
      if (!expectGrowthRefusal) throw error;
      const d=error.details;
      check(error instanceof RangeError && error.code==='TOO_LARGE', 'large workload did not give TOO_LARGE');
      check(d.declaredMaxBytes===4*GiB && d.limitBytes===d.memoryBytes && d.committedBytes===d.memoryBytes && d.limitBytes>0 && d.limitBytes<4*GiB, 'expansion refusal reported wrong reached/declared limit');
      check(error.message.includes('this browser refused to grow WebAssembly memory beyond') && error.message.includes('(declared maximum 4.00 GiB)'), 'missing browser expansion-refusal message');
      check(tda.ripsPersistence({coords:Float64Array.of(0,0,1,0),d:2}).pairs[0].length > 0, 'small call after TOO_LARGE failed');
      return {points:n,refused:true,recovered:true,message:error.message,details:d};
    }
    check(!expectGrowthRefusal, 'expected iOS expansion refusal, but workload succeeded');
    const counts = diagram.pairs.map(p => p.length / 2);
    const expected = [1048576, 3090577, 1880410, 0];
    check(JSON.stringify(counts) === JSON.stringify(expected), `capacity-benchmark native pair counts differ: ${counts}`);
    return { points: n, counts };
  } finally { tda.unload(); }
}
