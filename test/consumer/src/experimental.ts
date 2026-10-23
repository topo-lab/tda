/** `@topolab/tda-wasm/experimental`, typed: a prepared complex answering two queries. */
import { flatten, persistence, type Complex, type Diagram, type PersistenceOptions } from '@topolab/tda-wasm';
import { prepareComplex, type PreparedComplex } from '@topolab/tda-wasm/experimental';
import { expect, same } from './expect.js';

export function useExperimental(): void {
  const complex: Complex = flatten([
    { vertices: [0], filtration: 0 },
    { vertices: [1], filtration: 0 },
    { vertices: [2], filtration: 0 },
    { vertices: [0, 1], filtration: 1 },
    { vertices: [1, 2], filtration: 1 },
    { vertices: [0, 2], filtration: 2 },
    { vertices: [0, 1, 2], filtration: 3 }
  ]);
  const prepared: PreparedComplex = prepareComplex(complex);
  expect(prepared.size === 7 && prepared.scale === 'value' && !prepared.disposed, 'a prepared complex');
  for (const opts of [{ coeff: 2 }, { coeff: 5, minPersistence: 0.5 }] satisfies PersistenceOptions[]) {
    const fromHandle: Diagram = prepared.persistence(opts);
    const direct: Diagram = persistence(complex, opts);
    expect(fromHandle.coeff === opts.coeff, 'the handle answers in the asked field');
    expect(fromHandle.pairs.length === direct.pairs.length, 'same dimensions as persistence()');
    fromHandle.pairs.forEach((p, k) => same(p, Array.from(direct.pairs[k] ?? []), `prepared H${k}`));
  }
  same(prepared.persistence().pairs[1] ?? [], [2, 3], 'prepared H1');
  prepared.dispose();
  prepared.dispose();
  expect(prepared.disposed, 'dispose() is idempotent');
  let threw = false;
  try {
    prepared.persistence();
  } catch (e) {
    threw = e instanceof Error;
  }
  expect(threw, 'a disposed handle throws');
}
