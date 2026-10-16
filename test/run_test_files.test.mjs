/**
 * scripts/run_test_files.mjs, the runner `npm test` uses instead of
 * `node --test` (the parent of
 * `node --test` misreads its children's v8-framed reports on Node 22 and on
 * Node 24 before 24.18.0; see the script's header).
 *
 * Fails when: a failing test, or a process that exits non-zero after its
 * tests pass, does not fail the run; the summary line miscounts; the files'
 * output is not printed whole and in the order given; a child inherits
 * NODE_TEST_CONTEXT (it would then write v8 frames instead of a report);
 * --skip-tests does not leave out exactly the named file's matching tests;
 * the scripts the gate runs go back to `node --test`; c8 wrapped around the
 * runner does not see the children's code; a package.json script, a script
 * under scripts/ or a command in the README's Testing section runs test files
 * with `node --test` again.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { existsSync, mkdtempSync, readFileSync, readdirSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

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
  const ci = readFileSync(new URL('scripts/ci-local.sh', root), 'utf8');
  assert.match(ci, /^step test_node24 on24 npm test$/m);
  assert.match(ci, /^step test_node22 on22 npm test$/m);
});

// A command that starts node with --test (or --experimental-test-coverage, which
// needs it), in a shell command line.
const NODE_TEST = /\bnode\b[^&|;\n]*\s--(?:experimental-)?test\b/;

test('no package.json script runs node --test', () => {
  const pkg = JSON.parse(readFileSync(new URL('package.json', root), 'utf8'));
  const offenders = Object.entries(pkg.scripts).filter(([, command]) => NODE_TEST.test(command)).map(([name]) => name);
  assert.deepEqual(offenders, []);
  // The single-suite scripts and the coverage script name the runner instead.
  for (const name of ['test:persistence', 'test:rips', 'test:ellipsoid', 'test:ellipsoid-cech', 'test:mapper', 'test:ladder', 'coverage:ts']) {
    assert.match(pkg.scripts[name], /\bnode scripts\/run_test_files\.mjs test\/\S+\.test\.mjs/, name);
  }
});

test('the detector for node --test sees the forms a script could use', () => {
  for (const bad of ['node --test test/a.test.mjs', 'c8 node --test test/*.test.mjs', 'node --experimental-test-coverage --test x',
    'node --import ./x.mjs --test x', 'cd a && node --test x']) assert.match(bad, NODE_TEST, bad);
  for (const good of ['node scripts/run_test_files.mjs test/a.test.mjs', 'node scripts/check_box_oracle.mjs', 'tsc --noEmit',
    'cargo test --workspace', 'node scripts/run_test_files.mjs --skip-tests f ^x$ f']) assert.doesNotMatch(good, NODE_TEST, good);
});

test('no script under scripts/ and no README command runs test files with node --test', () => {
  const dir = new URL('scripts/', root);
  const offenders = [];
  for (const name of readdirSync(dir)) {
    if (name === 'run_test_files.mjs') continue; // its header explains the bug
    if (!/\.(py|sh|mjs|js)$/.test(name)) continue;
    const text = readFileSync(new URL(name, dir), 'utf8');
    // Shell and JS command lines, and Python lists ['node', '--test', ...].
    if (NODE_TEST.test(text) || /['"]node['"]\s*,\s*['"]--(?:experimental-)?test\b/.test(text)) offenders.push(`scripts/${name}`);
  }
  const readme = readFileSync(new URL('README.md', root), 'utf8');
  const testing = readme.slice(readme.indexOf('\n## Testing\n'), readme.indexOf('\n## Technical details\n'));
  if (NODE_TEST.test(testing)) offenders.push('README.md (Testing)');
  assert.deepEqual(offenders, []);
});

test('c8 around the runner reports the code the children ran', () => {
  const tmp = mkdtempSync(join(tmpdir(), 'run-test-files-c8-'));
  try {
    const c8 = new URL('node_modules/.bin/c8', root).pathname;
    const helper = fixture('covered_helper');
    const r = spawnSync(c8, ['--all=false', '--exclude=node_modules/**', '--include=test/fixtures/run_test_files/covered_helper.mjs', '--reporter=json', `--reports-dir=${tmp}/out`,
      `--temp-directory=${tmp}/raw`, process.execPath, runner, fixture('covered')], { encoding: 'utf8', cwd: root.pathname });
    assert.equal(r.status, 0, r.stdout + r.stderr);
    assert.ok(existsSync(`${tmp}/out/coverage-final.json`), r.stdout + r.stderr);
    const report = JSON.parse(readFileSync(`${tmp}/out/coverage-final.json`, 'utf8'));
    const entry = report[helper];
    assert.ok(entry, `no entry for ${helper}: ${Object.keys(report)}`);
    const hits = Object.values(entry.s);
    assert.ok(hits.some((n) => n > 0), 'no statement of the helper ran');
    assert.ok(hits.some((n) => n === 0), 'the unused function should show as not run');
  } finally {
    rmSync(tmp, { recursive: true, force: true });
  }
});
