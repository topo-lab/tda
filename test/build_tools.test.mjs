import { test } from 'node:test';
import assert from 'node:assert/strict';
import { mkdtempSync, readFileSync, writeFileSync, rmSync } from 'node:fs';
import { join } from 'node:path';
import { tmpdir } from 'node:os';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { probeModule, runProbe } from './fixtures/rosetta_probe.mjs';
import { countLaneReads } from '../scripts/f64_lane_reads.mjs';
import { spliceReadme, BEGIN_MARKER, END_MARKER } from '../scripts/gen-api-reference.mjs';

const cli = (script, ...args) => spawnSync(process.execPath, [
  fileURLToPath(new URL('../scripts/' + script, import.meta.url)), ...args
], { encoding: 'utf8' });

test('the lane-rewrite CLI produces a runnable module and reports both lane counts', async (t) => {
  const dir = mkdtempSync(join(tmpdir(), 'tda-lanes-'));
  t.after(() => rmSync(dir, { recursive: true, force: true }));
  const input = join(dir, 'probe.wasm');
  const output = join(dir, 'fixed.wasm');
  writeFileSync(input, probeModule());
  const lanes = (...args) => cli('f64_lane_reads.mjs', ...args);
  const usage = lanes('rewrite', input);
  assert.equal(usage.status, 2);
  assert.match(usage.stderr, /usage:/);
  assert.deepEqual(JSON.parse(lanes('count', input).stdout).f64x2, [5, 4]);
  const result = lanes('rewrite', input, output);
  assert.equal(result.status, 0, result.stderr);
  assert.match(result.stdout, /5 lane-0 and 4 lane-1/);
  const rewritten = readFileSync(output);
  assert.deepEqual(JSON.parse(lanes('count', output).stdout).f64x2, [0, 0]);
  const { got, want } = await runProbe(rewritten);
  for (const key of ["dist2", "lane0"]) assert.deepEqual(got[key], Array(3).fill(want[key]));
});

test('the lane scanner rejects malformed input at the offending instruction', () => {
  const module = (...section) => Uint8Array.of(0,97,115,109,1,0,0,0,...section);
  const body = (...bytes) => module(10,bytes.length+2,1,bytes.length,...bytes);
  for (const [input, reason] of [
    [module(10,128,128,128,128,128),/u32 LEB128/],
    [body(0,0x41,128,128,128,128,128),/LEB128 longer/],
    [body(0,0x41,1),/does not end/],
    [body(0,0x1c,1,0xff,0x0b),/select type/],
    [body(0,0xfc,18,0x0b),/unknown opcode 0xfc/],
    [body(0,0xfd,128,2,0x0b),/unknown opcode 0xfd/],
  ]) assert.throws(() => countLaneReads(input), reason);
});

test('the API generator checks the actual manual and rejects incomplete markers', () => {
  for (const marker of [BEGIN_MARKER, END_MARKER]) {
    assert.throws(() => spliceReadme(marker, 'replacement'), /missing the generated-section markers/);
  }
  const result = cli('gen-api-reference.mjs', '--check');
  assert.equal(result.status, 0, result.stderr);
  assert.match(result.stdout, /up to date.*@topolab\/tda: 143/);
});

test('the scanner respects immediate boundaries and refuses padded rewrites', async () => {
  const { rewriteLaneReads } = await import('../scripts/f64_lane_reads.mjs');
  const header = [0, 97, 115, 109, 1, 0, 0, 0];
  const body = (...b) => Uint8Array.of(...header, 10, b.length + 2, 1, b.length, ...b);
  for (const [input, reason] of [
    [body(1, 1, 0xff, 11), /local type/],
    [body(0, 0xd0, 0xff, 11), /ref.null type/],
    [body(0, 0x43, 0, 11), /read past the end/],
    [body(0, 0xfd), /read past the end/],
    [Uint8Array.of(...header, 10, 2, 0, 0), /bytes after its last body/]
  ]) assert.throws(() => countLaneReads(input), reason);
  const padded = body(0, 0xfd, 0xa1, 0, 1, 11);
  assert.deepEqual(countLaneReads(padded).f64x2, [0, 1]);
  assert.throws(() => rewriteLaneReads(padded), /padded opcode/);
  // An f32 constant, typed select, nullable reference and memory index
  // each have immediates. Bytes inside these must not be read as SIMD.
  const bytes = body(0, 0x43, 0xfd, 0x21, 0, 0, 0x1c, 1, 0x7d, 0xd0, 0x70,
    0xd1, 0x28, 0x40, 0, 0, 0x02, 0, 11, 0xfd, 0x1f, 3, 11);
  assert.deepEqual(countLaneReads(bytes), {
    f64x2: [0, 0], f32x4: [0, 0, 0, 1], i64x2: [0, 0], functions: 1
  });
  assert.deepEqual(rewriteLaneReads(bytes), { bytes, count: 0 });
});

test('the API generator refuses missing, duplicated and ungrouped functions', async () => {
  const { ENTRY_POINTS, generate } = await import('../scripts/gen-api-reference.mjs');
  const group = ENTRY_POINTS[0].groups[0];
  const names = group.functions;
  try {
    group.functions = [...names, 'absentExport'];
    assert.throws(() => generate(), /does not export as a function/);
    group.functions = [...names, 'load'];
    assert.throws(() => generate(), /load is listed twice/);
    group.functions = names.filter(name => name !== 'load');
    assert.throws(() => generate(), /exports functions in no group: load\./);
  } finally {
    group.functions = names;
  }
  const { section } = generate();
  const manual = readFileSync(new URL('../MANUAL.md', import.meta.url), 'utf8');
  assert.equal(spliceReadme(manual, section), manual);
});

test('the two declaration modules type-check and expose no runtime bindings', async t => {
  const { default: ts } = await import('typescript');
  const { pathToFileURL } = await import('node:url');
  const { cpSync } = await import('node:fs');
  const dir = mkdtempSync(join(tmpdir(), 'tda-typed-consumer-'));
  t.after(() => rmSync(dir, { recursive: true, force: true }));
  writeFileSync(join(dir, 'package.json'), JSON.stringify({ type: 'module' }));
  for (const name of ['types', 'memory']) {
    const source = new URL('../dist/' + name + '.js', import.meta.url);
    assert.deepEqual(Object.keys(await import(source)), []);
    const copy = join(dir, name + '.js');
    cpSync(source, copy);
    assert.deepEqual(Object.keys(await import(pathToFileURL(copy))), []);
  }
  // Follow declaration imports from the built package, including check.d.ts.
  const root = fileURLToPath(new URL('../dist/', import.meta.url));
  const consumer = join(dir, 'consumer.mts');
  writeFileSync(consumer, [
    'import type { Scale } from ' + JSON.stringify(join(root, 'types.js')) + ';',
    'import type { CapacityError } from ' + JSON.stringify(join(root, 'memory.js')) + ';',
    'export const units: Scale = "squaredRadius";',
    'export const code = (err: CapacityError): "TOO_LARGE" => err.code;',
    'export const bytes = (err: CapacityError): number => err.details.requestedBytes;'
  ].join('\n'));
  const program = ts.createProgram([consumer], { noEmit: true, strict: true,
    types: [], module: ts.ModuleKind.NodeNext, target: ts.ScriptTarget.ES2022 });
  assert.deepEqual(ts.getPreEmitDiagnostics(program).map(d => ts.flattenDiagnosticMessageText(d.messageText, '\n')), []);
});

test('the packer refuses the wrong manifest before staging a package', t => {
  const dir = mkdtempSync(join(tmpdir(), 'tda-package-input-'));
  t.after(() => rmSync(dir, { recursive: true, force: true }));
  for (const [manifest, message] of [
    [{name:'another-package',private:true}, /Expected a topolab engine package/],
    [{name:'@topolab/tda',private:false}, /Keep the source manifest private/],
    [{name:'@topolab/ot',version:'1.0.0',private:true}, /Unexpected WASM files/]
  ]) {
    writeFileSync(join(dir, 'package.json'), JSON.stringify(manifest));
    const r = cli('prepare-publication.mjs', dir);
    assert.equal(r.status, 1);
    assert.match(r.stderr, message);
  }
});

test('the lane verifier rejects bad framing, type-invalid code and incomplete rewrites', async()=>{
  const {verifyRewrite,rewriteLaneReads}=await import('../scripts/f64_lane_reads.mjs');
  const module=probeModule(), before=countLaneReads(module);
  const {bytes,count}=rewriteLaneReads(module);
  assert.throws(()=>countLaneReads(module.subarray(0,6)),/not a WebAssembly 1.0 module/);
  const bad=Uint8Array.from(module);
  bad[0]=255;
  assert.throws(()=>countLaneReads(bad),/not a WebAssembly 1.0 module/);
  // A function section without its type or code is framed but invalid.
  const invalid=Uint8Array.of(0,97,115,109,1,0,0,0,3,2,1,0);
  assert.throws(()=>verifyRewrite(before,invalid,0),/does not validate/);
  assert.throws(()=>verifyRewrite(before,module,0),/lane read is left/);
  // (v128) -> f32, f32x4.extract_lane 0
  const f32=Uint8Array.of(0,97,115,109,1,0,0,0,1,6,1,96,1,123,1,125,3,2,1,0,10,9,1,7,0,32,0,253,31,0,11);
  assert.equal(WebAssembly.validate(f32),true);
  assert.throws(()=>verifyRewrite(countLaneReads(f32),f32,0),/lane read is left/);
  const mismatch=/counts before and after/;
  assert.throws(()=>verifyRewrite(before,bytes,count+1),mismatch);
  for(const i of [0,1]){
    const wrong=structuredClone(before);
    wrong.i64x2[i]++;
    assert.throws(()=>verifyRewrite(wrong,bytes,count),mismatch);
  }
  assert.throws(()=>verifyRewrite({...before,functions:0},bytes,count),mismatch);
  verifyRewrite(before,bytes,count);
});

test('documentation absent on a symbol yields empty text',async()=>{
  const {docText}=await import('../scripts/gen-api-reference.mjs');
  assert.equal(docText(undefined),'');
  assert.equal(docText([{kind:'text',text:'  order  '}]),'order');
});
