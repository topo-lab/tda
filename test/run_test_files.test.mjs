/**
 * scripts/run_test_files.mjs, the runner `npm test` and
 * scripts/test_wasm_bindgen.sh use instead of `node --test` (the parent of
 * `node --test` misreads its children's v8-framed reports on Node 22 and on
 * Node 24 before 24.18.0; see the script's header).
 *
 * Fails when: a failing test, or a process that exits non-zero after its
 * tests pass, does not fail the run; the summary line miscounts; the files'
 * output is not printed whole and in the order given; a child inherits
 * NODE_TEST_CONTEXT (it would then write v8 frames instead of a report);
 * --skip-tests does not leave out exactly the named file's matching tests;
 * the scripts the gate runs go back to `node --test`.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { readFileSync } from 'node:fs';

const root = new URL('../', import.meta.url);
const runner = new URL('scripts/run_test_files.mjs', root).pathname;
const fixture = (name) => new URL(`test/fixtures/run_test_files/${name}.mjs`, root).pathname;

function run(files, env = {}, extra = []) {
  const r = spawnSync(process.execPath, [runner, ...extra, ...files.map(fixture)], {
    encoding: 'utf8',
    env: { ...process.env, ...env }
  });
  const lines = r.stdout.trimEnd().split('\n');
  return { status: r.status, stdout: r.stdout, stderr: r.stderr, summary: lines.at(-1) };
}

test('passing files: exit 0 and the reporters\' counts summed', () => {
  const r = run(['pass', 'pass']);
  assert.equal(r.status, 0, r.stdout + r.stderr);
  assert.equal(r.summary, 'run_test_files: files 2, failed 0; tests 6, suites 0, pass 4, fail 0, cancelled 0, skipped 2, todo 0');
});

test('a failing test fails the run and names its file', () => {
  const r = run(['pass', 'fail']);
  assert.equal(r.status, 1);
  assert.match(r.stdout, new RegExp(`^run_test_files: failed: ${fixture('fail')} \\(exit 1\\)$`, 'm'));
  assert.equal(r.summary, 'run_test_files: files 2, failed 1; tests 5, suites 0, pass 3, fail 1, cancelled 0, skipped 1, todo 0');
});

test('a process that exits non-zero fails the run although its tests pass', () => {
  const r = run(['exit_code']);
  assert.equal(r.status, 1);
  assert.match(r.stdout, new RegExp(`^run_test_files: failed: ${fixture('exit_code')} \\(exit 3\\)$`, 'm'));
  assert.equal(r.summary, 'run_test_files: files 1, failed 1; tests 1, suites 0, pass 1, fail 0, cancelled 0, skipped 0, todo 0');
});

test('each file\'s output is printed whole, in the order given, whichever finishes first', () => {
  // The first file sleeps, so the second finishes first.
  const r = run(['pass', 'report_context'], { FIXTURE_DELAY_MS: '300' }, ['--concurrency', '2']);
  assert.equal(r.status, 0, r.stdout + r.stderr);
  const headers = [...r.stdout.matchAll(/^=== (\S+): ok, /gm)].map((m) => m[1]);
  assert.deepEqual(headers, [fixture('pass'), fixture('report_context')]);
  const first = r.stdout.slice(r.stdout.indexOf('=== '), r.stdout.lastIndexOf('=== '));
  assert.match(first, /two/);
  assert.doesNotMatch(first, /NODE_TEST_CONTEXT=/);
});

test('children report in their own process even when the runner runs under node --test', () => {
  const r = run(['report_context'], { NODE_TEST_CONTEXT: 'child-v8' });
  assert.equal(r.status, 0, r.stdout + r.stderr);
  assert.match(r.stdout, /^NODE_TEST_CONTEXT=\(unset\)$/m);
  assert.equal(r.summary, 'run_test_files: files 1, failed 0; tests 1, suites 0, pass 1, fail 0, cancelled 0, skipped 0, todo 0');
});

test('--skip-tests leaves out a file\'s tests whose names match the pattern', () => {
  const r = run(['fail', 'pass'], {}, ['--skip-tests', fixture('fail'), '^fails$']);
  assert.equal(r.status, 0, r.stdout + r.stderr);
  assert.equal(r.summary, 'run_test_files: files 2, failed 0; tests 4, suites 0, pass 3, fail 0, cancelled 0, skipped 1, todo 0');
  // Only the named file: the same pattern elsewhere changes nothing.
  const other = run(['fail'], {}, ['--skip-tests', fixture('pass'), '^fails$']);
  assert.equal(other.status, 1);
  assert.equal(spawnSync(process.execPath, [runner, '--skip-tests', fixture('fail')], { encoding: 'utf8' }).status, 2);
});

test('a usage error exits 2', () => {
  assert.equal(spawnSync(process.execPath, [runner], { encoding: 'utf8' }).status, 2);
  assert.equal(spawnSync(process.execPath, [runner, '--concurrency', '0', fixture('pass')], { encoding: 'utf8' }).status, 2);
});

test('the gate\'s test scripts run test files through the runner, not node --test', () => {
  const pkg = JSON.parse(readFileSync(new URL('package.json', root), 'utf8'));
  assert.match(pkg.scripts.test, /node scripts\/run_test_files\.mjs test\/\*\.test\.mjs/);
  assert.doesNotMatch(pkg.scripts.test, /--test\b/);
  const bindgen = readFileSync(new URL('scripts/test_wasm_bindgen.sh', root), 'utf8');
  const code = bindgen.split('\n').filter((l) => !/^\s*#/.test(l)).join('\n');
  assert.doesNotMatch(code, /node --test/);
  assert.equal(code.match(/node "\$ROOT_DIR\/scripts\/run_test_files\.mjs"/g)?.length, 2);
});
