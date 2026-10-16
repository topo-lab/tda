// A CSP permitting WASM compilation but refusing string-generated JavaScript
// must still allow loading the real module and calling its wasm-bindgen functions.
import { test } from 'node:test';
import { execFileSync } from 'node:child_process';
import assert from 'node:assert/strict';
import { pathToFileURL } from 'node:url';
import { resolve } from 'node:path';

test('the shipped bindings load without eval or Function code generation', () => {
  const module = pathToFileURL(resolve('dist/index.js')).href;
  const source = `import {load, pointCloud, ripsPersistence, unload} from ${JSON.stringify(module)};
    await load();
    const d = ripsPersistence(pointCloud([[0,0],[1,0],[0,1]]), {maxDim:1,maxEdgeLength:2});
    if(d.pairs[0].length !== 6) throw new Error('Incorrect persistence');
    unload(); console.log('CSP PASS');`;
  const output = execFileSync(process.execPath, ['--disallow-code-generation-from-strings', '--input-type=module', '-e', source], { encoding: 'utf8' });
  assert.match(output, /CSP PASS/);
});
