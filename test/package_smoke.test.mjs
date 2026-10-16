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
    assert.strictEqual(filename, 'topolab-tda-wasm-0.3.0.tgz');
    const packagedPaths = new Set(files.map(file => file.path));

    for (const required of [
      'package.json',
      'dist/index.js',
      'dist/index.d.ts',
      'dist/load.js',
      'dist/pkg/tda_wasm.js',
      'dist/tda.wasm',
      'dist/ladder.js',
      'dist/ladder.d.ts',
      'dist/ladder/tda_ladder.js',
      'dist/ladder/tda_ladder.d.ts',
      'dist/ladder/tda_ladder_bg.wasm',
      'dist/mapper/index.js',
      'dist/experimental.js',
      'dist/experimental.d.ts',
      'dist/prepared.js',
      'docs/MIGRATION-0.3.md',
    ]) {
      assert.ok(packagedPaths.has(required), `${required} must be present in npm pack output`);
    }
    // The 0.2 file names and the Emscripten glue (until 2026-10-16) are gone.
    for (const gone of ['dist/persistent_cohomology.js', 'dist/persistent_cohomology.wasm', 'dist/flat_abi.js', 'dist/tda.mjs', 'src/persistent_cohomology.cpp']) {
      assert.ok(!packagedPaths.has(gone), `${gone} must not be in the package`);
    }

    execFileSync('tar', ['-xzf', join(scratch, filename), '-C', scratch]);
    const fixture = join(scratch, 'consumer');
    const scope = join(fixture, 'node_modules', '@topolab');
    mkdirSync(scope, { recursive: true });
    renameSync(join(scratch, 'package'), join(scope, 'tda-wasm'));
    const installed = join(scope, 'tda-wasm');

    const consumer = `
      import * as tda from '@topolab/tda-wasm';
      import { readFileSync } from 'node:fs';
      import { fileURLToPath } from 'node:url';
      await tda.load();
      if (tda.version() !== '0.3.0') throw new Error('version ' + tda.version());
      const image = {
        values: Float64Array.from([
          100, 100, 100, 100, 100,
          100,   0,   0,   0, 100,
          100,   0, 100,   0, 100,
          100,   0,   0,   0, 100,
          100, 100, 100, 100, 100,
        ]),
        shape: [5, 5],
      };
      const D = tda.cubicalPersistence(image);
      if (!(D.pairs[1] instanceof Float64Array) || D.pairs[1][0] !== 0 || D.pairs[1][1] !== 100) {
        throw new Error('packaged WASM did not recover the expected H1 interval: ' + JSON.stringify(D));
      }
      const V = tda.cubicalPersistence({ values: Float64Array.from([0, 0, 0, 0, 5, 0, 0, 0, 0]), shape: [3, 3] }, { construction: 'V' });
      if (V.pairs[1][0] !== 0 || V.pairs[1][1] !== 5) throw new Error('packaged WASM did not expose vertex cubical persistence');
      // The Rust core is linked into the same module: Rips and an exact distance.
      const square = tda.ripsPersistence(tda.pointCloud([[0, 0], [1, 0], [1, 1], [0, 1]]));
      if (square.pairs[0].length !== 8 || square.pairs[1][1] !== Math.SQRT2) {
        throw new Error('packaged WASM did not compute the Rips diagram of the square: ' + JSON.stringify(square));
      }
      if (tda.diagramWasserstein([0, 1], [], { order: 2 }).distance !== 0.5) {
        throw new Error('packaged WASM did not compute the exact Wasserstein distance');
      }
      // The binary is exported at @topolab/tda-wasm/tda.wasm and loads from bytes.
      const bytes = readFileSync(fileURLToPath(import.meta.resolve('@topolab/tda-wasm/tda.wasm')));
      tda.unload();
      await tda.load(bytes);
      if (!tda.isLoaded()) throw new Error('load(bytes) failed');

      const ladder = await import('@topolab/tda-wasm/ladder');
      await ladder.load();
      if (ladder.version() !== '0.3.0') throw new Error('ladder version ' + ladder.version());
      // A hollow triangle in both rows, filled at column 2 in the upper row
      // only: one H_1 class, coupled across the rows.
      const hollow = {
        n: 2,
        simplices: [[0], [1], [2], [0, 1], [1, 2], [0, 2], [0, 1, 2]],
        lower: [1, 1, 1, 1, 1, 1, 0],
        upper: [1, 1, 1, 1, 1, 1, 2],
      };
      const approx = ladder.intervalApproximation(hollow, { dim: 1 });
      const record = ladder.connectedPersistenceDiagram(approx, { title: 'smoke', provenance: 'package smoke test' });
      const c = record.couplings[0];
      if (record.couplings.length !== 1 || c.upper.death !== 2 || c.lower.death !== 3 || record.upper[0].death !== 2 || record.lower[0].death !== 3) {
        throw new Error('packaged ladder engine did not compute the expected diagram: ' + JSON.stringify(record));
      }
      const ladderBytes = readFileSync(fileURLToPath(import.meta.resolve('@topolab/tda-wasm/ladder.wasm')));
      if (ladderBytes.length < 1000) throw new Error('ladder.wasm');

      const { mapper } = await import('@topolab/tda-wasm/mapper');
      const m = mapper(tda.pointCloud([[0, 0], [1, 0], [2, 0], [3, 0]]), {
        filter: { method: 'coordinate', axis: 0 },
        cover: { intervals: 2, overlap: 0.5 },
        cluster: { method: 'threshold_components', epsilon: 1.5 },
      });
      if (m.schema !== 'topolab.mapper.v1' || m.provenance.engine !== '@topolab/tda-wasm') throw new Error('mapper record');

      // The experimental entry uses the root's loaded module.
      const { prepareComplex } = await import('@topolab/tda-wasm/experimental');
      const prepared = prepareComplex({ vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 0, 1] });
      if (prepared.persistence({ coeff: 3 }).pairs[0].length !== 4) throw new Error('prepared persistence');
      prepared.dispose();
      if (!prepared.disposed || 'prepareComplex' in tda) throw new Error('prepared lifecycle or root export');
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
        load,
        flatten,
        materialize,
        persistence,
        pointCloud,
        type Complex,
        type Diagram,
        type PointCloud,
        type Simplex,
      } from '@topolab/tda-wasm';
      import { intervalApproximation, type CpdRecordV1, type LadderFiltration } from '@topolab/tda-wasm/ladder';
      import { mapper, type MapperRecordV1 } from '@topolab/tda-wasm/mapper';
      import { prepareComplex, type PreparedComplex } from '@topolab/tda-wasm/experimental';

      void load();
      const simplices: Simplex[] = [{ vertices: [0], filtration: 0 }];
      const complex: Complex = flatten(simplices);
      const diagram: Diagram = persistence(complex, { coeff: 3 });
      const h0: Float64Array | undefined = diagram.pairs[0];
      const objects: Simplex[] = materialize(complex);
      const cloud: PointCloud = pointCloud([[0, 1]]);
      console.log(h0, objects, cloud);
      const f: LadderFiltration = { n: 1, simplices: [[0]], lower: [1], upper: [1] };
      const delta: Int32Array = intervalApproximation(f, { dim: 0 }).delta;
      const schema: CpdRecordV1['schema'] = 'topoLab.cpd.v1';
      const record: MapperRecordV1 | null = typeof mapper === 'function' ? null : null;
      console.log(delta, schema, record);
      const prepared: PreparedComplex = prepareComplex(complex);
      const again: Diagram = prepared.persistence({ coeff: 3, minPersistence: 0 });
      const gone: boolean = prepared.disposed;
      prepared.dispose();
      console.log(again, gone);
    `);
    execFileSync(
      resolve(packageRoot, 'node_modules/typescript/bin/tsc'),
      [
        '--noEmit',
        '--strict',
        '--target', 'ES2022',
        '--module', 'NodeNext',
        '--moduleResolution', 'NodeNext',
        '--lib', 'ES2022,DOM',
        '--types', 'node',
        '--typeRoots', resolve(packageRoot, 'node_modules/@types'),
        typeConsumer,
      ],
      { cwd: fixture, encoding: 'utf8' }
    );

    for (const wasmPath of ['dist/tda.wasm', 'dist/ladder/tda_ladder_bg.wasm']) {
      const wasm = readFileSync(join(installed, wasmPath));
      for (const privatePathMarker of ['/Users/', '/home/runner/work/', '\\Users\\']) {
        assert.strictEqual(
          wasm.includes(Buffer.from(privatePathMarker)),
          false,
          `packaged ${wasmPath} must not contain local path marker ${privatePathMarker}`
        );
      }
    }

    const buildInfo = JSON.parse(readFileSync(join(installed, 'dist/build_info.json'), 'utf8'));
    // No GUDHI library in the package since 2026-10-05 (rust/tda-core/src/geometry/sampling.rs
    // is an edited port of one GUDHI function, not a library use): not in
    // the build record, not in the module (no GUDHI or Boost name or header
    // path in the binary), and no shipped source includes a GUDHI or Boost
    // header.
    assert.strictEqual('gudhi_version' in buildInfo, false);
    assert.strictEqual('gudhi_include_dir' in buildInfo, false);
    assert.match(buildInfo.sources, /no GUDHI, Boost, Eigen or CGAL/);
    const packagedWasm = readFileSync(join(installed, 'dist/tda.wasm')).toString('latin1');
    assert.doesNotMatch(packagedWasm, /gudhi|boost/i, 'the packaged module names neither GUDHI nor Boost');
    for (const path of packagedPaths) {
      if (!/\.(c|cc|cpp|h|hh|hpp)$/.test(path)) continue;
      const text = readFileSync(join(installed, path), 'utf8');
      assert.doesNotMatch(text, /#\s*include\s*[<"](gudhi|boost)\//, `${path} includes a GUDHI or Boost header`);
    }
  } finally {
    rmSync(scratch, { recursive: true, force: true });
  }
});
