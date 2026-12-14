# TDA API

Start with the example below, then browse the function reference.

## Quick start

Save as `quickstart.mjs` in a project that has the package installed and run
`node quickstart.mjs`.

```js
import { load, pointCloud, ripsPersistence } from '@topolab/tda';

await load(); // once, before the first call

// The corners of a unit square. The four components merge as the edges
// appear at distance 1; the loop they close is created then and is filled at
// the diagonal, 2^(1/2).
const points = pointCloud([[0, 0], [1, 0], [1, 1], [0, 1]]);
const diagram = ripsPersistence(points, { maxDim: 1 });

console.log(diagram.scale);                // 'edgeLength'
console.log(Array.from(diagram.pairs[0])); // [0, 1, 0, 1, 0, 1, 0, Infinity]
console.log(Array.from(diagram.pairs[1])); // [1, 1.4142135623730951]
```

`pairs[k]` is a flat array `[birth, death, birth, death, …]` for the
homology of dimension `k`. A death of `Infinity` means the class persists through
the end of the computed filtration. With a finite cutoff, it may
be destroyed at a larger scale. The comment after each `console.log` is the value
it prints, written as JavaScript.

## API reference

- {@link index | Core API}
- {@link ladder | Ladder API}
- {@link experimental | Experimental API}
