#!/usr/bin/env node
/**
 * The consumer test: the package as a user installs it, used from typed
 * TypeScript.
 *
 *   node test/consumer/run.mjs [--keep]
 *
 * 1. `npm pack` the built package (npm run build first) into a temp dir and
 *    install the tarball offline into a fresh `"type": "module"` project
 *    (the package has no runtime dependencies).
 * 2. Type-check test/consumer/src/*.ts against the installed package with the
 *    repository's own TypeScript, under two strict configurations with
 *    skipLibCheck off, so the shipped .d.ts files are checked too:
 *      node     module/moduleResolution NodeNext, lib ES2022, @types/node
 *      bundler  module ESNext, moduleResolution Bundler, lib ES2022 + DOM,
 *               no Node types (every file but the Node entry main.ts)
 *    Both with strict, exactOptionalPropertyTypes and
 *    noUncheckedIndexedAccess. rejected.ts holds `@ts-expect-error` lines,
 *    each of which fails the check if the wrong usage below it compiles.
 * 3. Emit with the node configuration and run build/main.js in this Node,
 *    which asserts concrete results (and a TOO_LARGE refusal, on a copy of
 *    the module limited to 64 MiB).
 * 4. Coverage guard: every value export test/exports.test.mjs lists
 *    (ROOT_VALUES, LADDER_VALUES, EXPERIMENTAL_VALUES) must be imported from
 *    its entry point and called in a consumer file that runs, so a new
 *    export needs a typed consumer use.
 *
 * Exit status 0 when every step passed.
 */
import { execFileSync } from 'node:child_process';
import { cpSync, existsSync, mkdirSync, mkdtempSync, readFileSync, readdirSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import ts from 'typescript';
import { smallMemory } from '../small-memory.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const root = resolve(here, '../..');
const keep = process.argv.includes('--keep');
const npmCli = process.env.npm_execpath ?? resolve(dirname(process.execPath), '../lib/node_modules/npm/bin/npm-cli.js');
const tsc = join(root, 'node_modules/typescript/bin/tsc');

const ENTRY = {
  '@topolab/tda-wasm': 'ROOT_VALUES',
  '@topolab/tda-wasm/ladder': 'LADDER_VALUES',
  '@topolab/tda-wasm/experimental': 'EXPERIMENTAL_VALUES'
};
/** Files that are type-checked but not run (or only helpers): they do not count for coverage. */
const NOT_RUN = new Set(['rejected.ts', 'expect.ts']);

function fail(message) {
  console.error(`consumer: ${message}`);
  process.exitCode = 1;
}

function run(cmd, args, cwd) {
  return execFileSync(cmd, args, { cwd, encoding: 'utf8', stdio: ['ignore', 'pipe', 'pipe'] });
}

/** The value lists of test/exports.test.mjs, by name. */
function exportLists() {
  const text = readFileSync(join(root, 'test/exports.test.mjs'), 'utf8');
  const lists = {};
  for (const name of Object.values(ENTRY)) {
    const m = text.match(new RegExp(`const ${name} = \\[([\\s\\S]*?)\\];`));
    if (!m) throw new Error(`test/exports.test.mjs has no ${name}`);
    lists[name] = [...m[1].matchAll(/'([A-Za-z0-9_]+)'/g)].map((x) => x[1]);
    if (lists[name].length === 0) throw new Error(`${name} is empty`);
  }
  return lists;
}

/** For each entry point, the exported names called in `files` (imported by value, then called). */
function calledExports(files) {
  const called = Object.fromEntries(Object.keys(ENTRY).map((k) => [k, new Set()]));
  for (const file of files) {
    const source = ts.createSourceFile(file, readFileSync(file, 'utf8'), ts.ScriptTarget.ES2022, true);
    const locals = new Map(); // local name -> [specifier, exported name]
    for (const st of source.statements) {
      if (!ts.isImportDeclaration(st) || !ts.isStringLiteral(st.moduleSpecifier)) continue;
      const spec = st.moduleSpecifier.text;
      const clause = st.importClause;
      if (!(spec in ENTRY) || !clause || clause.isTypeOnly) continue;
      const bindings = clause.namedBindings;
      if (!bindings || !ts.isNamedImports(bindings)) continue;
      for (const el of bindings.elements) {
        if (el.isTypeOnly) continue;
        locals.set(el.name.text, [spec, (el.propertyName ?? el.name).text]);
      }
    }
    const visit = (node) => {
      if (ts.isCallExpression(node) && ts.isIdentifier(node.expression) && locals.has(node.expression.text)) {
        const [spec, name] = locals.get(node.expression.text);
        called[spec].add(name);
      }
      ts.forEachChild(node, visit);
    };
    visit(source);
  }
  return called;
}

const compilerCommon = {
  target: 'ES2022',
  strict: true,
  exactOptionalPropertyTypes: true,
  noUncheckedIndexedAccess: true,
  skipLibCheck: false,
  forceConsistentCasingInFileNames: true,
  noEmit: true
};
const CONFIGS = {
  node: {
    compilerOptions: {
      ...compilerCommon,
      module: 'NodeNext',
      moduleResolution: 'NodeNext',
      lib: ['ES2022'],
      types: ['node'],
      // The repository's @types/node: a user's would be installed; this
      // keeps the install offline and the package's own dependencies none.
      typeRoots: [join(root, 'node_modules/@types')]
    },
    // node-shim/dom-names.d.ts: the known LoadSource defect (see that file).
    include: ['src/*.ts', 'node-shim/*.d.ts']
  },
  bundler: {
    compilerOptions: {
      ...compilerCommon,
      module: 'ESNext',
      moduleResolution: 'Bundler',
      lib: ['ES2022', 'DOM'],
      types: []
    },
    include: ['src/*.ts'],
    exclude: ['src/main.ts']
  }
};

if (!existsSync(join(root, 'dist/index.d.ts')) || !existsSync(join(root, 'dist/tda.wasm'))) {
  console.error('consumer: no built package; run npm run build first');
  process.exit(1);
}

const work = mkdtempSync(join(tmpdir(), 'tda-wasm-consumer-'));
try {
  // 1. Pack and install offline.
  const [{ filename }] = JSON.parse(run(process.execPath, [npmCli, 'pack', '--json', '--ignore-scripts', '--pack-destination', work], root));
  const project = join(work, 'project');
  mkdirSync(project);
  writeFileSync(join(project, 'package.json'), JSON.stringify({ name: 'tda-wasm-consumer', private: true, type: 'module' }, null, 2));
  run(process.execPath, [npmCli, 'install', join(work, filename), '--offline', '--no-audit', '--no-fund', '--ignore-scripts'], project);
  const installed = join(project, 'node_modules/@topolab/tda-wasm');
  const deps = readdirSync(join(project, 'node_modules')).filter((d) => !d.startsWith('.'));
  if (deps.join() !== '@topolab') fail(`the install brought more than the package: ${deps.join(', ')}`);
  console.log(`installed ${filename} (${run('tar', ['-tzf', join(work, filename)], work).trim().split('\n').length} files)`);

  cpSync(join(here, 'src'), join(project, 'src'), { recursive: true });
  cpSync(join(here, 'node-shim'), join(project, 'node-shim'), { recursive: true });
  // The package's module with a 64 MiB maximum, for the TOO_LARGE use.
  writeFileSync(join(project, 'limited.wasm'), smallMemory(readFileSync(join(installed, 'dist/tda.wasm'))));

  // 2. Type-check under each configuration.
  for (const [name, config] of Object.entries(CONFIGS)) {
    const file = `tsconfig.${name}.json`;
    writeFileSync(join(project, file), JSON.stringify(config, null, 2));
    try {
      run(process.execPath, [tsc, '-p', file], project);
      const o = config.compilerOptions;
      console.log(`tsc ${name}: ok (module ${o.module}, moduleResolution ${o.moduleResolution}, lib ${o.lib.join('+')}, skipLibCheck false)`);
    } catch (e) {
      fail(`tsc ${name} failed:\n${e.stdout}${e.stderr}`);
    }
  }

  // The known defect is still there: without the shim the node configuration
  // fails, only in dist/source.d.ts, only on the three DOM names.
  {
    const config = structuredClone(CONFIGS.node);
    config.include = ['src/*.ts'];
    writeFileSync(join(project, 'tsconfig.node-noshim.json'), JSON.stringify(config, null, 2));
    let out = '';
    try {
      run(process.execPath, [tsc, '-p', 'tsconfig.node-noshim.json'], project);
    } catch (e) {
      out = `${e.stdout}${e.stderr}`;
    }
    const errors = out.split('\n').filter((l) => /error TS/.test(l));
    const onlyKnown = errors.length > 0 && errors.every((l) =>
      l.startsWith('node_modules/@topolab/tda-wasm/dist/source.d.ts(') && /'(RequestInfo|BufferSource|WebAssembly)'/.test(l));
    if (errors.length === 0) fail('LoadSource no longer needs the DOM lib: delete test/consumer/node-shim and its use in run.mjs');
    else if (!onlyKnown) fail(`tsc node without the shim fails for another reason:\n${out}`);
    else console.log(`tsc node without the shim: fails as pinned (${errors.length} errors in dist/source.d.ts: LoadSource names DOM-only types)`);
  }

  // 3. Emit (node configuration) and run.
  if (!process.exitCode) {
    try {
      run(process.execPath, [tsc, '-p', 'tsconfig.node.json', '--noEmit', 'false', '--outDir', 'build', '--rootDir', 'src'], project);
      const out = run(process.execPath, ['build/main.js'], project);
      process.stdout.write(out);
      if (!/^consumer ok$/m.test(out)) fail('build/main.js did not finish');
    } catch (e) {
      fail(`running the emitted consumer failed:\n${e.stdout ?? ''}${e.stderr ?? e.message}`);
    }
  }

  // 4. Coverage guard.
  const lists = exportLists();
  const runnable = readdirSync(join(here, 'src')).filter((f) => f.endsWith('.ts') && !NOT_RUN.has(f)).map((f) => join(here, 'src', f));
  const called = calledExports(runnable);
  let missing = 0;
  for (const [spec, listName] of Object.entries(ENTRY)) {
    const absent = lists[listName].filter((n) => !called[spec].has(n));
    missing += absent.length;
    if (absent.length) fail(`${listName}: no typed consumer call of ${absent.map((n) => `${spec} ${n}`).join(', ')}`);
    else console.log(`coverage ${spec}: ${lists[listName].length} of ${lists[listName].length} value exports called`);
  }
  if (missing === 0 && !process.exitCode) console.log('consumer test passed');
} finally {
  if (keep) console.log(`kept ${work}`);
  else rmSync(work, { recursive: true, force: true });
}
