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
