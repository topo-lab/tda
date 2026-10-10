import { execFileSync } from 'node:child_process';
import {
  mkdtempSync,
  mkdirSync,
  readFileSync,
  renameSync,
  rmSync,
  writeFileSync,
} from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { test } from 'node:test';
import assert from 'node:assert';

const packageRoot = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const npmCli = process.env.npm_execpath ?? resolve(
  dirname(process.execPath),
  '../lib/node_modules/npm/bin/npm-cli.js'
);

test('packed package imports by name and runs its bundled WASM', () => {
  const scratch = mkdtempSync(join(tmpdir(), 'tda-wasm-pack-'));

  try {
    const output = execFileSync(
      process.execPath,
      [npmCli, 'pack', '--json', '--ignore-scripts', '--pack-destination', scratch],
      { cwd: packageRoot, encoding: 'utf8' }
    );
    const [{ filename, files }] = JSON.parse(output);
    const packagedPaths = new Set(files.map(file => file.path));

    for (const required of [
      'package.json',
      'dist/index.js',
      'dist/index.d.ts',
      'dist/persistent_cohomology.js',
      'dist/persistent_cohomology.wasm',
      'dist/ladder.js',
      'dist/ladder.d.ts',
      'dist/ladder/tda_ladder.js',
      'dist/ladder/tda_ladder.d.ts',
      'dist/ladder/tda_ladder_bg.wasm',
    ]) {
      assert.ok(packagedPaths.has(required), `${required} must be present in npm pack output`);
    }

    execFileSync('tar', ['-xzf', join(scratch, filename), '-C', scratch]);
    const fixture = join(scratch, 'consumer');
    const nodeModules = join(fixture, 'node_modules');
    mkdirSync(nodeModules, { recursive: true });
    renameSync(join(scratch, 'package'), join(nodeModules, 'tda-wasm'));

    const consumer = `
      import { GudhiPersistentCohomology, materialize } from 'tda-wasm';
      const gudhi = new GudhiPersistentCohomology();
      await gudhi.initialize();
      const image = [
        100, 100, 100, 100, 100,
        100,   0,   0,   0, 100,
        100,   0, 100,   0, 100,
        100,   0,   0,   0, 100,
        100, 100, 100, 100, 100,
      ];
      const result = gudhi.computeCubicalPersistence2D(image, 5, 5);
      if (!(result instanceof Float64Array)) throw new Error('pairs are not a Float64Array');
      const loop = materialize(result).find(pair =>
        pair.dimension === 1 && pair.birth === 0 && pair.death === 100
      );
      if (!loop) throw new Error('packaged WASM did not recover the expected H1 interval');
      const vertexResult = gudhi.computeCubicalPersistenceFromVertices2D([
        0, 0, 0,
        0, 5, 0,
        0, 0, 0,
      ], 3, 3);
      const vertexLoop = materialize(vertexResult).find(pair =>
        pair.dimension === 1 && pair.birth === 0 && pair.death === 5
      );
      if (!vertexLoop) throw new Error('packaged WASM did not expose vertex cubical persistence');
      // The Rust core is linked into the same module: Rips and an exact distance.
      const square = materialize(gudhi.computeRipsPersistence([0, 0, 1, 0, 1, 1, 0, 1], 2, 1));
      if (square.length !== 5 || square[4].death !== Math.SQRT2) {
        throw new Error('packaged WASM did not compute the Rips diagram of the square: ' + JSON.stringify(square));
      }
      if (gudhi.computeWassersteinDistance([{ dimension: 1, birth: 0, death: 1 }], [], 2) !== 0.5) {
        throw new Error('packaged WASM did not compute the exact Wasserstein distance');
      }
      gudhi.dispose();

      const ladder = await import('tda-wasm/ladder');
      await ladder.initLadder();
      // A hollow triangle in both rows, filled at column 2 in the upper row
      // only: one H_1 class, coupled across the rows.
      const hollow = {
        n: 2,
        simplices: [[0], [1], [2], [0, 1], [1, 2], [0, 2], [0, 1, 2]],
        lower: [1, 1, 1, 1, 1, 1, 0],
        upper: [1, 1, 1, 1, 1, 1, 2],
      };
      const approx = ladder.intervalApproximation(hollow, { dimension: 1 });
      const record = ladder.connectedPersistenceDiagram(approx, { title: 'smoke', provenance: 'package smoke test' });
      const c = record.couplings[0];
      if (record.couplings.length !== 1 || c.upper.death !== 2 || c.lower.death !== 3 || record.upper[0].death !== 2 || record.lower[0].death !== 3) {
        throw new Error('packaged ladder engine did not compute the expected diagram: ' + JSON.stringify(record));
      }
      console.log('package smoke ok');
    `;
    const smokeOutput = execFileSync(
      process.execPath,
      ['--input-type=module', '--eval', consumer],
      { cwd: fixture, encoding: 'utf8' }
    );
    assert.match(smokeOutput, /package smoke ok/);

    const typeConsumer = join(fixture, 'consumer.ts');
    writeFileSync(typeConsumer, `
      import {
        GudhiPersistentCohomology,
        flatten,
        materialize,
        type FlatSimplices,
        type PersistencePair,
      } from 'tda-wasm';
      import type { Simplex } from 'tda-wasm/types';
      import { intervalApproximation, type CpdRecordV1, type LadderFiltration } from 'tda-wasm/ladder';

      const gudhi = new GudhiPersistentCohomology();
      const simplices: Simplex[] = [{ vertices: [0], filtration: 0 }];
      const complex: FlatSimplices = flatten(simplices);
      const pairs: Float64Array = gudhi.computePersistence(complex);
      const objects: PersistencePair[] = materialize(pairs);
      console.log(objects);
      const f: LadderFiltration = { n: 1, simplices: [[0]], lower: [1], upper: [1] };
      const delta: Int32Array = intervalApproximation(f, { dimension: 0 }).delta;
      const schema: CpdRecordV1['schema'] = 'topoLab.cpd.v1';
      console.log(delta, schema);
    `);
    execFileSync(
      resolve(packageRoot, 'node_modules/typescript/bin/tsc'),
      [
        '--noEmit',
        '--strict',
        '--target', 'ES2022',
        '--module', 'NodeNext',
        '--moduleResolution', 'NodeNext',
        typeConsumer,
      ],
      { cwd: fixture, encoding: 'utf8' }
    );

    for (const wasmPath of ['tda-wasm/dist/persistent_cohomology.wasm', 'tda-wasm/dist/ladder/tda_ladder_bg.wasm']) {
      const wasm = readFileSync(join(nodeModules, wasmPath));
      for (const privatePathMarker of ['/Users/', '/home/runner/work/', '\\Users\\']) {
        assert.strictEqual(
          wasm.includes(Buffer.from(privatePathMarker)),
          false,
          `packaged ${wasmPath} must not contain local path marker ${privatePathMarker}`
        );
      }
    }

    const buildInfo = JSON.parse(readFileSync(
      join(nodeModules, 'tda-wasm/dist/build_info.json'),
      'utf8'
    ));
    // No GUDHI library in the package since 2026-10-05 (src/geom/sampling.hpp
    // is an edited port of one GUDHI function, not a library use): not in
    // the build record, not in the module (no GUDHI or Boost name or header
    // path in the binary), and no shipped source includes a GUDHI or Boost
    // header.
    assert.strictEqual('gudhi_version' in buildInfo, false);
    assert.strictEqual('gudhi_include_dir' in buildInfo, false);
    assert.match(buildInfo.sources, /no GUDHI, Boost, Eigen or CGAL/);
    const packagedWasm = readFileSync(join(nodeModules, 'tda-wasm/dist/persistent_cohomology.wasm')).toString('latin1');
    assert.doesNotMatch(packagedWasm, /gudhi|boost/i, 'the packaged module names neither GUDHI nor Boost');
    for (const path of packagedPaths) {
      if (!/\.(c|cc|cpp|h|hh|hpp)$/.test(path)) continue;
      const text = readFileSync(join(nodeModules, 'tda-wasm', path), 'utf8');
      assert.doesNotMatch(text, /#\s*include\s*[<"](gudhi|boost)\//, `${path} includes a GUDHI or Boost header`);
    }
  } finally {
    rmSync(scratch, { recursive: true, force: true });
  }
});
