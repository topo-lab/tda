import { readFileSync } from 'node:fs';
import { test } from 'node:test';
import assert from 'node:assert';

const readme = readFileSync(new URL('../README.md', import.meta.url), 'utf8');

test('README documents the cubical argument order and result type', () => {
  assert.match(
    readme,
    /computeCubicalComplex\(dimensions: number\[\], data: number\[\] \| Float64Array\): CubicalCells/
  );
  assert.match(
    readme,
    /computeCubicalComplex\(\[5\], timeSeries\)/
  );
  assert.doesNotMatch(
    readme,
    /computeCubicalComplex\(timeSeries, \[5\]\)/
  );
});

test('README image example uses native cubical persistence', () => {
  const imageSection = readme.slice(
    readme.indexOf('### 2. Image Processing'),
    readme.indexOf('### 3. Machine Learning Feature Extraction')
  );

  assert.match(imageSection, /computeCubicalPersistence2D\(imageData, width, height\)/);
  assert.doesNotMatch(imageSection, /computePersistence\(cubical\.simplices\)/);
  assert.doesNotMatch(imageSection, /computeBettiCurve\(cubical\.simplices/);
});

test('README distinguishes vertex and top-cell cubical filtrations', () => {
  assert.match(readme, /top-dimensional-cell[\s\S]*T-filtration/);
  assert.match(readme, /vertex lower-star filtration[\s\S]*V-filtration/);
  assert.match(
    readme,
    // Parameter name comes from the generated reference, so it is the name the
    // wrapper actually declares.
    /computeCubicalPersistenceFromVertices2D\(vertexData: number\[\] \| Float64Array, width: number, height: number\): Float64Array/
  );
  assert.match(readme, /current API covers 2D V-filtrations only/);
});
