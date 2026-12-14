#!/usr/bin/env node
/**
 * Runs the package, as `npm pack` ships it, in a headless browser: loaded by
 * the browser's own ES module loader, and bundled by Vite, esbuild and
 * webpack. Every page runs the calls of checks.mjs and the runner compares
 * each result exactly with the same calls in Node (encode.mjs).
 *
 *   node test/browser/run.mjs [--browsers chrome,webkit,firefox,edge|safari,ios] [--targets a,b] [--keep] [--chrome-path PATH]
 *
 * Needs the built package (npm run build) and a Chrome (/Applications/Google
 * Chrome.app, /usr/bin/google-chrome or chromium, or CHROME_PATH /
 * --chrome-path; "chrome" is the installed Chrome, driven by Playwright). WebKit is Playwright's own WebKit build
 * (npx playwright install webkit), not Safari: it runs when installed and is
 * reported as skipped when it is not (a single --browsers webkit makes it required).
 * Firefox is also Playwright's build (npx playwright install firefox), with
 * the same optional-install behaviour as WebKit.
 *
 * Exit status 0 when every page agreed with Node, 1 otherwise.
 */
import { execFileSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { cp, mkdir, mkdtemp, readFile, rm, writeFile } from 'node:fs/promises';
import { existsSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { browserDisposition } from './availability.mjs';
import { firstDifference } from './encode.mjs';
import { serve } from './server.mjs';
import { builders } from './build.mjs';

const HERE = dirname(fileURLToPath(import.meta.url));
const PKG = resolve(HERE, '../..');
const NPM = process.env.npm_execpath ?? resolve(dirname(process.execPath), '../lib/node_modules/npm/bin/npm-cli.js');

const args = process.argv.slice(2);
const opt = (name, fallback) => { const i = args.indexOf(name); return i < 0 ? fallback : args[i + 1]; };
const wantBrowsers = opt('--browsers', 'chrome,webkit,firefox,edge').split(',');
const keep = args.includes('--keep');
const memory4gib = args.includes('--memory-4gib');
const CHROME_CANDIDATES = [
  '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
  '/usr/bin/google-chrome-stable',
  '/usr/bin/google-chrome',
  '/usr/bin/chromium',
  '/usr/bin/chromium-browser'
];
const chromePath = opt('--chrome-path', process.env.CHROME_PATH ?? CHROME_CANDIDATES.find((p) => existsSync(p)) ?? CHROME_CANDIDATES[0]);

/** target: how the page is made. `serve` options go to the server. */
const TARGETS = {
  direct: { page: 'direct', title: 'no bundler, import map' },
  'direct-octet-stream': { page: 'direct', title: 'no bundler, .wasm served as application/octet-stream', wasmType: 'application/octet-stream' },
  vite: { bundler: 'vite', title: 'Vite production build' },
  esbuild: { bundler: 'esbuild', title: 'esbuild bundle, wasm files copied next to it' },
  webpack: { bundler: 'webpack', title: 'webpack 5 production build' },
  'esbuild-no-wasm': { bundler: 'esbuild', title: 'esbuild bundle without the wasm files (must fail cleanly)', negative: true }
};
const wantTargets = opt('--targets', Object.keys(TARGETS).join(',')).split(',');
if (memory4gib && wantTargets.some(t => t !== 'direct' && t !== 'direct-octet-stream')) throw new Error('--memory-4gib requires --targets direct or direct-octet-stream (loads generated glue directly)');
for (const t of wantTargets) if (!TARGETS[t]) { console.error(`unknown target ${t}`); process.exit(2); }

const sha256 = async (file) => createHash('sha256').update(await readFile(file)).digest('hex');
const log = (...a) => console.log(...a);
const failures = [];
const fail = (where, what) => { failures.push(`${where}: ${what}`); log(`  FAIL ${where}: ${what}`); };

// 1. The package as shipped: npm pack, unpacked as node_modules/@topolab/tda of a consumer directory.
if (!existsSync(join(PKG, 'dist/tda.wasm')) || !existsSync(join(PKG, 'dist/index.js'))) {
  console.error('run.mjs: dist/ is not built; run npm run build first');
  process.exit(2);
}
const work = await mkdtemp(join(tmpdir(), 'tda-wasm-browser-'));
const t0 = Date.now();
let exitCode = 1;
try {
  const packed = JSON.parse(execFileSync(process.execPath, [NPM, 'pack', '--json', '--ignore-scripts', '--pack-destination', work], { cwd: PKG, encoding: 'utf8' }));
  const tarball = join(work, packed[0].filename);
  const consumer = join(work, 'consumer');
  const packageDir = join(consumer, 'node_modules/@topolab/tda');
  await mkdir(dirname(packageDir), { recursive: true });
  execFileSync('tar', ['-xzf', tarball, '-C', work]);
  await cp(join(work, 'package'), packageDir, { recursive: true });
  log(`package: ${packed[0].filename} (${packed[0].files.length} files), unpacked to ${packageDir}`);
  const wasmSha = { tda: await sha256(join(packageDir, 'dist/tda.wasm')), ladder: await sha256(join(packageDir, 'dist/ladder/tda_ladder_bg.wasm')) };
  if (wasmSha.tda !== await sha256(join(PKG, 'dist/tda.wasm'))) throw new Error('the packed tda.wasm differs from dist/tda.wasm');

  // The app sources, beside the shared checks.
  const apps = join(consumer, 'apps');
  await mkdir(apps, { recursive: true });
  for (const f of ['checks.mjs', 'encode.mjs', 'memory-4gib.mjs']) await cp(join(HERE, f), join(apps, f));
  for (const f of ['main.js', 'negative.js', 'direct.html', 'report.js']) await cp(join(HERE, 'app', f), join(apps, f));
  await cp(join(HERE, 'node-reference.mjs'), join(consumer, 'node-reference.mjs'));
  for (const f of ['checks.mjs', 'encode.mjs', 'memory-4gib.mjs']) await cp(join(HERE, f), join(consumer, f));

  // 2. The reference: the same checks in Node, importing the package by name.
  const nodeOut = execFileSync(process.execPath, ['node-reference.mjs'], { cwd: consumer, encoding: 'utf8', maxBuffer: 1 << 28, env: { ...process.env, TDA_TEST_4GIB: memory4gib ? '1' : '0' } });
  const reference = JSON.parse(nodeOut);
  log(`node ${process.version}: reference recorded (${Object.keys(reference.exact).length} results, ${nodeOut.length} bytes)`);
  if (/false/.test(JSON.stringify(reference.flags))) fail('node', `a flag is false: ${JSON.stringify(reference.flags)}`);

  // 3. Build every target.
  const site = join(consumer, 'site');
  const built = {};
  for (const name of wantTargets) {
    const t = TARGETS[name];
    const dir = join(site, name);
    if (t.page === 'direct') {
      await mkdir(dir, { recursive: true });
      await cp(join(apps, 'direct.html'), join(dir, 'index.html'));
      await cp(join(apps, 'main.js'), join(dir, 'main.js'));
      await cp(join(apps, 'report.js'), join(dir, 'report.js'));
      await cp(join(apps, 'checks.mjs'), join(dir, 'checks.mjs'));
      await cp(join(apps, 'encode.mjs'), join(dir, 'encode.mjs'));
      await cp(join(apps, 'memory-4gib.mjs'), join(dir, 'memory-4gib.mjs'));
      built[name] = { bundler: 'none', files: ['index.html', 'main.js'] };
    } else {
      const s = Date.now();
      try {
        built[name] = await builders[t.bundler]({ appDir: apps, outDir: dir, entry: t.negative ? 'negative.js' : 'main.js', packageDir, copyWasm: !t.negative });
      } catch (e) {
        fail(`${name} build`, String(e && e.message ? e.message : e).split('\n').slice(0, 12).join('\n    '));
        built[name] = null;
        continue;
      }
      built[name].seconds = (Date.now() - s) / 1000;
    }
    const wasmFiles = built[name].files.filter((f) => f.endsWith('.wasm'));
    log(`built ${name}: ${built[name].bundler}, ${built[name].files.length} files${wasmFiles.length ? `, wasm: ${wasmFiles.join(', ')}` : ', no wasm file'}${built[name].seconds ? ` (${built[name].seconds}s)` : ''}`);
    if (!t.negative && t.bundler) {
      const shas = new Set();
      for (const f of wasmFiles) shas.add(await sha256(join(dir, f)));
      for (const [which, sha] of Object.entries(wasmSha)) if (!shas.has(sha)) fail(`${name} build`, `the output has no copy of ${which}.wasm (${wasmFiles.join(', ') || 'no wasm file'})`);
    }
  }

  // 4. The browsers.
  const { chromium, webkit, firefox } = await import('playwright');
  const edgePath = opt('--edge-path', process.env.EDGE_PATH ?? [
    '/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge',
    '/usr/bin/microsoft-edge', '/usr/bin/microsoft-edge-stable'
  ].find(existsSync) ?? '');
  const launchers = {
    edge: { label: 'Microsoft Edge (installed)', launch: () => chromium.launch({ executablePath: edgePath, headless: true }), available: () => existsSync(edgePath) },
    safari: { label: 'Safari (POST-back)', gui: true, available: () => existsSync('/Applications/Safari.app'),
      open: (url) => execFileSync('open', ['-a', 'Safari', url]) },
    ios: { label: 'iOS Simulator Safari (POST-back)', gui: true,
      available: () => process.platform === 'darwin' && existsSync('/usr/bin/xcrun'),
      open: (url) => execFileSync('xcrun', ['simctl', 'openurl', process.env.TDA_IOS_DEVICE ?? 'booted', url]) },
    chrome: { label: 'Chrome (installed, via Playwright)', launch: () => chromium.launch({ executablePath: chromePath, headless: true }), available: () => existsSync(chromePath) },
    firefox: { label: 'Playwright Firefox', launch: () => firefox.launch({ headless: true }), available: () => existsSync(firefox.executablePath()) },
    webkit: { label: 'Playwright WebKit (not Safari)', launch: () => webkit.launch({ headless: true }), available: () => existsSync(webkit.executablePath()) }
  };
  const summary = [];
  if (wantBrowsers.includes('chrome') && wantTargets.includes('direct')) {
    execFileSync(process.execPath, ['--test', join(HERE, 'examples.mjs')], {
      cwd: PKG, env: { ...process.env, CHROME_PATH: chromePath }, stdio: 'inherit'
    });
  }
  for (const b of wantBrowsers) {
    const L = launchers[b];
    if (!L) { console.error(`unknown browser ${b}`); process.exit(2); }
    const disposition = browserDisposition(L.available(), wantBrowsers.length === 1 || b === 'chrome' || L.gui);
    if (disposition !== 'RUN') {
      if (disposition === 'FAIL') { fail(b, `${L.label} is not installed`); } else log(`SKIP ${b}: not installed`);
      summary.push({ browser: b, skipped: true });
      continue;
    }
    const browser = L.gui ? null : await L.launch();
    log(`\n${b}: ${L.label} ${browser?.version() ?? ''}`);
    for (const name of wantTargets) {
      const t = TARGETS[name];
      if (!built[name]) { log(`FAIL ${`${b}/${name}`.padEnd(28)} not built`); summary.push({ browser: b, target: name, ok: false }); continue; }
      const server = await serve(consumer, { wasmType: t.wasmType });
      const context = browser ? await browser.newContext() : null;
      const page = context ? await context.newPage() : null;
      const problems = [];
      const consoleErrors = [];
      page?.on('pageerror', (e) => problems.push(`page error: ${e.message}`));
      page?.on('console', (m) => { if (m.type() === 'error') consoleErrors.push(m.text()); });
      const started = Date.now();
      let outcome = null;
      try {
        if (L.gui) {
          const waiting = server.waitForResult(Number(process.env.TDA_BROWSER_TIMEOUT_MS ?? 120000));
          try { L.open(`${server.url}/site/${name}/?postback${memory4gib ? '&memory4gib='+(b==='ios'?'refusal':'full') : ''}`); } catch (e) { await server.close(); await waiting.catch(() => {}); throw e; }
          outcome = await waiting;
          log(`  user agent: ${outcome.userAgent}`);
        } else {
        await page.goto(`${server.url}/site/${name}/${memory4gib ? '?memory4gib' : ''}`, { waitUntil: 'load' });
        await page.waitForFunction(() => window.__tda && window.__tda.done, null, { timeout: Number(process.env.TDA_BROWSER_TIMEOUT_MS ?? 120000), polling: 100 });
        outcome = await page.evaluate(() => window.__tda);
        }
      } catch (e) {
        problems.push(`no result: ${e.message.split('\n')[0]}`);
      }
      const seconds = ((Date.now() - started) / 1000).toFixed(1);
      const where = `${b}/${name}`;
      const before = failures.length;
      if (!outcome?.done) fail(where, 'page did not return a completed result');
      if (t.negative) {
        const r = outcome?.result;
        const ok = r && r.rejected === true && /^fetching the WebAssembly module failed: 404/.test(r.message) && r.isLoaded === false && r.notLoadedError === '@topolab/tda is not loaded: await load() first';
        if (!ok) fail(where, `a bundle without the wasm file did not fail cleanly: ${JSON.stringify(outcome)}`);
      } else if (outcome?.error) {
        fail(where, `the page threw: ${outcome.error}`);
      } else if (outcome?.result) {
        const { exact, flags } = outcome.result;
        if (memory4gib) log(`  4 GiB evidence: ${JSON.stringify(outcome.result.extra.memory4gib)}; workload ${JSON.stringify(exact.memory4gibWorkload)}`);
        for (const k of new Set([...Object.keys(reference.exact), ...Object.keys(exact)])) {
          if (memory4gib && b==='ios' && k==='memory4gibWorkload') continue; // iOS has its own asserted TOO_LARGE contract in extra.
          if (!(k in exact) || !(k in reference.exact)) { fail(where, `result "${k}" is missing in ${k in exact ? 'Node' : 'the browser'}`); continue; }
          const d = firstDifference(reference.exact[k], exact[k]);
          if (d !== null) fail(where, `result "${k}" differs from Node at ${d}`);
        }
        const falseFlags = (o, path = 'flags') => Object.entries(o).flatMap(([k, v]) => (v && typeof v === 'object' ? falseFlags(v, `${path}.${k}`) : v === true ? [] : [`${path}.${k}`]));
        const bad = falseFlags(flags);
        if (bad.length) fail(where, `false: ${bad.join(', ')}`);
        const missing = falseFlags(reference.flags).length ? [] : Object.keys(reference.flags).filter((k) => !(k in flags));
        if (missing.length) fail(where, `flags missing: ${missing.join(', ')}`);
        // The wasm files were found: both served with 200 and the right bytes.
        const served = server.log.filter((e) => e.path.endsWith('.wasm') && e.status === 200);
        for (const [which, sha] of Object.entries(wasmSha)) if (!served.some((e) => e.sha256 === sha)) fail(where, `${which}.wasm was never served from the build output`);
        const wrong = served.filter((e) => e.type !== (t.wasmType ?? 'application/wasm'));
        if (wrong.length) fail(where, `served with the wrong type: ${wrong.map((e) => e.path).join(', ')}`);
        const unexpected404 = server.log.filter((e) => e.status === 404 && !e.path.endsWith('/does-not-exist.wasm') && !e.path.endsWith('/favicon.ico'));
        if (unexpected404.length) fail(where, `404 for ${unexpected404.map((e) => e.path).join(', ')}`);
        if (!outcome.wasm || outcome.wasm.length < 2) fail(where, `the page fetched fewer than two wasm files: ${JSON.stringify(outcome.wasm)}`);
      } else {
        fail(where, 'page returned no result');
      }
      // The only console errors allowed: the browser's note about the one URL the checks fetch on purpose.
      const stray = consoleErrors.filter((m) => !(/404|Not Found/.test(m) && (/does-not-exist|Failed to load resource/.test(m))));
      if (!t.negative) for (const m of stray) problems.push(`console error: ${m}`);
      if (t.negative) for (const m of stray.filter((m) => !/404|Not Found/.test(m))) problems.push(`console error: ${m}`);
      for (const p of problems) fail(where, p);
      log(`${failures.length === before ? 'ok  ' : 'FAIL'} ${where.padEnd(28)} ${t.title} (${seconds}s)`);
      summary.push({ browser: b, target: name, ok: failures.length === before, seconds });
      if (L.gui && process.env.TDA_BROWSER_EVIDENCE_DIR) {
        await mkdir(process.env.TDA_BROWSER_EVIDENCE_DIR, { recursive: true });
        const file = join(process.env.TDA_BROWSER_EVIDENCE_DIR, `${b}-${name}.png`);
        if (b === 'ios') execFileSync('xcrun', ['simctl', 'io', process.env.TDA_IOS_DEVICE ?? 'booted', 'screenshot', file]);
        else execFileSync('screencapture', ['-x', file]);
      }
      await context?.close();
      await server.close();
    }
    await browser?.close();
  }
  log(`\n${failures.length ? `${failures.length} failure(s)` : 'all pages agree with Node'}; ${((Date.now() - t0) / 1000).toFixed(0)}s`);
  exitCode = failures.length ? 1 : 0;
} catch (e) {
  console.error(e && e.stack ? e.stack : e);
  exitCode = 1;
} finally {
  if (keep) log(`kept: ${work}`); else await rm(work, { recursive: true, force: true });
}
process.exit(exitCode);
