// Seeded, native Rust/C++ differential comparison, including malformed records.
import assert from 'node:assert/strict';
import { mkdirSync, writeFileSync } from 'node:fs';
import { resolve, join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { spawnSync } from 'node:child_process';

const out = resolve(process.argv[2]);
mkdirSync(out, { recursive: true });
let state = 0x5a17a6;
const random = () => {
  state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
  return state / 2 ** 32;
};
const below = (n) => Math.floor(random() * n);
const pick = (a) => a[below(a.length)];
const exceptional = [NaN, -NaN, Infinity, -Infinity, -0, 0.5, 2147483648, -2147483649, 1e100, 0.0000005];
const frames = [];
const counts = { generated: 0, mutations: 0, arbitrary: 0, compact: 0, compact_mutations: 0 };
function add(records, category) {
  for (const values of [false, true]) {
    const b = Buffer.alloc(16 + 8 * records.length);
    b.writeBigUInt64LE(BigInt(values), 0);
    b.writeBigUInt64LE(BigInt(records.length), 8);
    records.forEach((x, i) => b.writeDoubleLE(x, 16 + 8 * i));
    frames.push(b);
    counts[category]++;
  }
}
// `base` null: distinct random 32-bit ids (the engine's hash map). A number:
// the ids base, base + 1, ... shuffled (the engine's table indexed by id).
function zigzag(seed, base, category) {
  const n = 3 + below(5), top = 1 + below(4);
  const cells = [];
  const ids = new Set();
  for (let mask = 1; mask < 1 << n; mask++) {
    const vertices = Array.from({ length: n }, (_, v) => v).filter((v) => mask & (1 << v));
    if (vertices.length > top + 1) continue;
    let id = base === null ? 0 : base + cells.length;
    while (base === null && (id = below(2 ** 32) | 0, ids.has(id)));
    ids.add(id);
    cells.push({ mask, id, dim: vertices.length - 1, faceMasks: vertices.length === 1 ? [] : vertices.map((v) => mask ^ (1 << v)) });
  }
  if (base !== null) {
    for (let j = cells.length - 1; j > 0; j--) {
      const k = below(j + 1); [cells[j].id, cells[k].id] = [cells[k].id, cells[j].id];
    }
  }
  const byMask = new Map(cells.map((c) => [c.mask, c]));
  const live = new Set();
  const records = [];
  const starts = [];
  const direction = pick([-1, 0, 1]);
  let value = seed % 13 === 0 ? -0 : direction * 0.125;
  for (let step = 0, steps = 30 + below(180); step < steps; step++) {
    const inserts = cells.filter((c) => !live.has(c.mask) && c.faceMasks.every((m) => live.has(m)));
    const removes = cells.filter((c) => live.has(c.mask) && !cells.some((x) => live.has(x.mask) && x.faceMasks.includes(c.mask)));
    const insert = removes.length === 0 || (inserts.length !== 0 && random() < 0.57);
    const cell = pick(insert ? inserts : removes);
    if (!cell) break;
    if (random() < 0.7) value += direction * pick([0.125, 0.5, 1]);
    starts.push(records.length);
    const faces = insert ? cell.faceMasks.map((m) => byMask.get(m).id) : [];
    for (let j = faces.length - 1; j > 0; j--) {
      const k = below(j + 1); [faces[j], faces[k]] = [faces[k], faces[j]];
    }
    records.push(insert ? 0 : 1, cell.id, insert ? cell.dim : 0, value, faces.length, ...faces);
    if (insert) live.add(cell.mask); else live.delete(cell.mask);
  }
  if (seed % 17 === 0 && records.length) {
    records[3] = direction < 0 ? Infinity : -Infinity;
    records[starts.at(-1) + 3] = direction < 0 ? -Infinity : Infinity;
  }
  add(records, category);
  const bad = records.slice();
  const start = pick(starts);
  switch (seed % 10) {
    case 0: bad.length = below(bad.length); break;
    case 1: bad[start] = pick([2, -1, 0.5, NaN]); break;
    case 2: bad[start + 1] = pick(exceptional); break;
    case 3: bad[start + 2] = pick([-1, 2147483647, 0.5, NaN]); break;
    case 4: bad[start + 3] = pick(exceptional); break;
    case 5: bad[start + 4] = pick([-1, 999999, 0.5, Infinity]); break;
    case 6: bad.push(1, records[1], 0, value, 0); break;
    case 7: bad.push(0, records[1], 0, value, 0); break;
    case 8: bad.push(0, 123, 1, value, 2, 1234, 5678); break;
    case 9: if (bad[start + 4]) bad[start + 5] = pick(exceptional); else bad[start + 2] = -2; break;
  }
  add(bad, base === null ? 'mutations' : 'compact_mutations');
}
for (let seed = 0; seed < 12000; seed++) zigzag(seed, null, 'generated');
for (let i = 0; i < 5000; i++) {
  const records = Array.from({ length: below(40) }, () => random() < 0.2 ? pick(exceptional) : below(8) - 3);
  add(records, 'arbitrary');
}
for (let seed = 12000; seed < 18000; seed++) {
  zigzag(seed, pick([0, 1, -64, 1000, -2147483648, 2147483647 - 127]), 'compact');
}
const corpus = join(out, 'differential.bin');
writeFileSync(corpus, Buffer.concat(frames));
function run(name) {
  const r = spawnSync(join(out, name), [corpus], { encoding: 'utf8', maxBuffer: 256 * 2 ** 20 });
  assert.equal(r.status, 0, r.stderr);
  writeFileSync(join(out, `${name}-differential.txt`), r.stdout);
  return r.stdout.trimEnd().split('\n');
}
const cpp = run('cpp'), rust = run('rust');
assert.equal(cpp.length, frames.length);
assert.equal(rust.length, frames.length);
// Darwin's libc prints negative NaN as "nan"; Emscripten's musl prints
// "-nan". Do not change either engine to hide that host-only difference.
const hostFormatting = [];
for (let i = 0; i < cpp.length; i++) {
  if (cpp[i] === rust[i]) continue;
  assert.equal(cpp[i].replace(/676f74206e616e$/, '676f74202d6e616e'), rust[i], `frame ${i}, seed 0x5a17a6`);
  hostFormatting.push(i);
}
// Each such frame holds a NaN with its sign bit set: the two texts spell the
// same input number, a value both engines read identically.
const negativeNaNBits = new Set();
for (const i of hostFormatting) {
  const b = frames[i];
  let found = false;
  for (let o = 16; o < b.length; o += 8) {
    const x = b.readBigUInt64LE(o);
    if (x >> 63n && Number.isNaN(b.readDoubleLE(o))) { found = true; negativeNaNBits.add(x.toString(16)); }
  }
  assert.ok(found, `frame ${i} has no negative NaN`);
}
// Compare the complete corpus with the actual baseline WebAssembly module,
// including signed NaNs and all value bits, not just the native oracle.
// The module built from this checkout (dist/) is held to the same output.
const before = await import(pathToFileURL(join(out, 'before/dist/index.js')));
const { call } = await import(pathToFileURL(join(out, 'before/dist/load.js')));
const after = await import('../../dist/index.js');
const { call: callAfter } = await import('../../dist/load.js');
await before.load(); await after.load();
const bits = (v) => {
  const b = Buffer.alloc(8);
  return Array.from(v, (x) => { b.writeDoubleLE(x); return b.readBigUInt64LE().toString(16).padStart(16, '0'); }).join('');
};
for (let i = 0; i < frames.length; i++) {
  const b = frames[i], n = Number(b.readBigUInt64LE(8));
  const records = Float64Array.from({ length: n }, (_, j) => b.readDoubleLE(16 + j * 8));
  const outcome = (via) => {
    try {
      const result = via((m) => m.zigzagPersistenceFlat(records, !!b.readBigUInt64LE()));
      return `ok ${bits(result.indices)} ${bits(result.values ?? [])}`;
    } catch (e) { return `error ${Buffer.from(e.message).toString('hex')}`; }
  };
  assert.equal(rust[i], outcome(call), `baseline wasm frame ${i}`);
  assert.equal(rust[i], outcome(callAfter), `this checkout's wasm frame ${i}`);
}
before.unload(); after.unload();
const summary = {
  seed: '0x5a17a6', frames: frames.length, categories: counts,
  diagrams: cpp.filter((s) => s.startsWith('ok ')).length,
  errors: cpp.filter((s) => s.startsWith('error ')).length,
  wasm_mismatches: 0, after_wasm_mismatches: 0, native_mismatches: hostFormatting.length,
  native_host_formatting: 'Darwin libc drops the sign of negative NaN in std::to_string; Emscripten musl and Rust preserve it',
  native_host_formatting_nan_bits: [...negativeNaNBits],
  native_host_formatting_example: hostFormatting.length === 0 ? null : {
    frame: hostFormatting[0],
    cpp: Buffer.from(cpp[hostFormatting[0]].slice(6), 'hex').toString(),
    rust: Buffer.from(rust[hostFormatting[0]].slice(6), 'hex').toString(),
  },
  native_other_mismatches: 0, comparison: 'ordered index/value IEEE-754 bits and UTF-8 error payloads',
};
writeFileSync(join(out, 'differential.json'), JSON.stringify(summary, null, 2) + '\n');
console.log(JSON.stringify(summary, null, 2));
