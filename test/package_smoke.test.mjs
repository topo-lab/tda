import { execFileSync } from 'node:child_process';
import {
  mkdtempSync,
  mkdirSync,
  renameSync,
  rmSync,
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
    ]) {
      assert.ok(packagedPaths.has(required), `${required} must be present in npm pack output`);
    }

    execFileSync('tar', ['-xzf', join(scratch, filename), '-C', scratch]);
    const fixture = join(scratch, 'consumer');
    const nodeModules = join(fixture, 'node_modules');
    mkdirSync(nodeModules, { recursive: true });
    renameSync(join(scratch, 'package'), join(nodeModules, 'tda-wasm'));

    const consumer = `
      import { GudhiPersistentCohomology } from 'tda-wasm';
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
      const loop = result.pairs.find(pair =>
        pair.dimension === 1 && pair.birth === 0 && pair.death === 100
      );
      if (!loop) throw new Error('packaged WASM did not recover the expected H1 interval');
      const vertexResult = gudhi.computeCubicalPersistenceFromVertices2D([
        0, 0, 0,
        0, 5, 0,
        0, 0, 0,
      ], 3, 3);
      const vertexLoop = vertexResult.pairs.find(pair =>
        pair.dimension === 1 && pair.birth === 0 && pair.death === 5
      );
      if (!vertexLoop) throw new Error('packaged WASM did not expose vertex cubical persistence');
      gudhi.dispose();
      console.log('package smoke ok');
    `;
    const smokeOutput = execFileSync(
      process.execPath,
      ['--input-type=module', '--eval', consumer],
      { cwd: fixture, encoding: 'utf8' }
    );
    assert.match(smokeOutput, /package smoke ok/);
  } finally {
    rmSync(scratch, { recursive: true, force: true });
  }
});
