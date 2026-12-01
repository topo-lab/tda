/**
 * The flags of a RIVET input file that rivetPresentation honours besides
 * the bifiltration's own: `--homology` (the degree when none is given) and
 * `--xbins` / `--ybins` (RIVET's coarsening), and the empty bifiltration.
 * The expected Betti numbers are those RIVET 1.1.0 printed for the same
 * files (`rivet_console <file> --betti`, `-H` as the degree).
 *
 * Checks:
 *  H1 --homology is the degree without `degree`; `degree` overrides it, as
 *     `-H` does; the result's `degree` is the degree used; 0 without both
 *  H2 a malformed --homology, --xbins or --ybins: a TypeError when it is
 *     not a number, a RangeError when out of range, naming the line
 *  B1 bins over the bifiltration's range, the least grade not a grid value
 *  B2 an axis with at most `bins` distinct grades in the bifiltration is
 *     left as it is, even when the module has fewer
 *  B3 degree-Rips: minus the degrees from the largest to 0
 *  B4 a bifiltration: every grade of every cell
 *  B5 a grade equal to a grid value in decimal is rounded to that value
 *  E1 a bifiltration file with no simplex is the zero module, as the FIRep
 *     `0 0 0` is
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { load, rivetPresentation, parseRivetInput, bigradedBetti } from '../dist/index.js';

await load();

/** ξ₀, ξ₁, ξ₂ of the module of `text`, each as sorted [x, y] pairs (repeated by multiplicity). */
function xi(text, opts) {
  const b = bigradedBetti(rivetPresentation(text, opts));
  return [b.b0, b.b1, b.b2].map((g) => {
    const v = [];
    for (let i = 0; i < g.length; i += 2) v.push([g[i], g[i + 1]]);
    return v.sort((p, q) => p[0] - q[0] || p[1] - q[1]);
  });
}

/** The Betti numbers of `text` are `want`, to 1e-12. */
function same(text, opts, want) {
  const got = xi(text, opts);
  want.forEach((w, k) => {
    const sorted = [...w].sort((p, q) => p[0] - q[0] || p[1] - q[1]);
    const near = (a, b) => Math.abs(a - b) <= 1e-12 * Math.max(1, Math.abs(b));
    assert.ok(
      got[k].length === sorted.length && got[k].every((g, i) => near(g[0], sorted[i][0]) && near(g[1], sorted[i][1])),
      `${JSON.stringify(text)} ξ${k}: ${JSON.stringify(got[k])}, expected ${JSON.stringify(sorted)}`
    );
  });
}

/** rivetPresentation(text) must throw cls with a message matching re. */
function refuses(text, cls, re) {
  assert.throws(
    () => rivetPresentation(text),
    (e) => {
      assert.ok(e instanceof cls, `${e.name}: ${e.message}`);
      assert.match(e.message, re);
      return true;
    }
  );
}

const SQUARE_AND_TWO = '--datatype points_fn\n0 0 0 0 3 5\n0 0\n1 0\n1 1\n0 1\n5 5\n9 9\n';
const withFlags = (text, flags) => text.replace(/^(--datatype \S+\n)/, `$1${flags}\n`);

test('H1: --homology is the degree unless one is given', () => {
  const file = withFlags(SQUARE_AND_TWO, '--homology 1');
  const h1 = [[[0, 1]], [[0, Math.SQRT2]], []];
  const h0 = [
    [[0, 0], [0, 0], [0, 0], [0, 0], [3, 0], [5, 0]],
    [[0, 1], [0, 1], [0, 1], [3, Math.sqrt(32)], [5, Math.sqrt(32)]],
    []
  ];
  same(file, undefined, h1);
  same(file, { degree: 0 }, h0);
  same(SQUARE_AND_TWO, undefined, h0);
  assert.equal(rivetPresentation(file).degree, 1);
  assert.equal(rivetPresentation(file, {}).degree, 1);
  assert.equal(rivetPresentation(file, { degree: 0 }).degree, 0);
  assert.equal(rivetPresentation(SQUARE_AND_TWO).degree, 0);
  // parseRivetInput keeps the flag among the others.
  assert.equal(parseRivetInput(file).flags.homology, '1');
});

test('H2: a malformed --homology, --xbins or --ybins, naming its line', () => {
  refuses(withFlags(SQUARE_AND_TWO, '--homology x'), TypeError, /^line 2: --homology must be an integer from 0 to 254, got "x"$/);
  refuses(withFlags(SQUARE_AND_TWO, '--homology'), TypeError, /^line 2: --homology must be an integer from 0 to 254, got no value$/);
  refuses(withFlags(SQUARE_AND_TWO, '--homology -1'), RangeError, /^line 2: --homology must be an integer from 0 to 254, got "-1"$/);
  refuses(withFlags(SQUARE_AND_TWO, '--homology 255'), RangeError, /^line 2: --homology must be an integer from 0 to 254, got "255"$/);
  refuses(withFlags(SQUARE_AND_TWO, '--xbins ten'), TypeError, /^line 2: --xbins must be a non-negative integer, got "ten"$/);
  refuses(withFlags(SQUARE_AND_TWO, '--ybins 2.5'), RangeError, /^line 2: --ybins must be a non-negative integer, got "2.5"$/);
  // A malformed flag is refused even with a degree given, as RIVET refuses the file.
  assert.throws(() => rivetPresentation(withFlags(SQUARE_AND_TWO, '--homology x'), { degree: 0 }), TypeError);
  assert.throws(() => parseRivetInput(withFlags(SQUARE_AND_TWO, '--xbins -1')), RangeError);
});

const LINE = '--datatype points_fn\n0 1 2 3 4\n0 0\n1 0\n3 0\n6 0\n10 0\n';

test('B1: bins over the range of the bifiltration\'s grades', () => {
  // x: 4/3, 8/3, 4 over [0, 4]; y: 2.5, 5, 7.5, 10 over [0, 10].
  same(withFlags(LINE, '--xbins 3\n--ybins 4'), undefined, [[[4 / 3, 2.5], [4, 2.5], [4, 2.5]], [[4, 5], [4, 5]], []]);
  // The values from 2: 10/3, 14/3, 6.
  same(withFlags(LINE.replace('0 1 2 3 4', '2 3 4 5 6'), '--xbins 3\n--ybins 4'), undefined, [
    [[10 / 3, 2.5], [6, 2.5], [6, 2.5]],
    [[6, 5], [6, 5]],
    []
  ]);
  // Up to the longest edge kept (5), not --maxdist.
  same(withFlags(LINE, '--maxdist 5.5\n--ybins 2'), undefined, [[[0, 2.5], [3, 2.5], [4, 2.5]], [[3, 5], [4, 5]], []]);
  // --xreverse: over the negated values, -5 and 0.
  same(withFlags(LINE.replace('0 1 2 3 4', '0 0 0 1 10'), '--xreverse\n--xbins 2'), undefined, [
    [[-5, 0], [0, 0], [0, 0], [0, 0], [0, 0]],
    [[0, 1], [0, 2], [0, 3], [0, 4]],
    []
  ]);
});

test('B2: at most `bins` distinct grades leaves the axis, counted on the bifiltration', () => {
  // 5 values of x and 10 of y (0 and nine distances): left as they are.
  same(withFlags(LINE, '--xbins 5\n--ybins 10'), undefined, xi(LINE));
  // In degree 1 the module's grades all have x = 0, the bifiltration's x are 0, 3 and 5.
  same(withFlags(SQUARE_AND_TWO, '--homology 1\n--xbins 2'), undefined, [[[2.5, 1]], [[2.5, Math.SQRT2]], []]);
  same(withFlags(SQUARE_AND_TWO, '--homology 1\n--xbins 3'), undefined, [[[0, 1]], [[0, Math.SQRT2]], []]);
});

test('B3: degree-Rips, minus the degrees from the largest to 0', () => {
  const points = '--datatype points\n0 0\n1 0\n3 0\n6 0\n10 0\n';
  same(withFlags(points, '--xbins 3'), undefined, [
    [[-8 / 3, 3], [-4 / 3, 2], [0, 0], [0, 0], [0, 0], [0, 0], [0, 0]],
    [[-4 / 3, 3], [0, 1], [0, 2], [0, 2], [0, 3], [0, 4]],
    []
  ]);
  // An equilateral triangle: degrees 0 and 2 only, -1 counted too.
  same('--datatype metric\n--xbins 2\n1 1\n1\n', undefined, [[[-1, 1], [0, 0], [0, 0], [0, 0]], [[0, 1], [0, 1], [0, 1]], []]);
});

test('B4: a bifiltration, every grade of every cell', () => {
  const file = '--datatype bifiltration\n--xbins 3\n--ybins 3\n0 ; 2 3\n1 ; 3 3\n2 ; 4 5\n3 ; 9 4\n0 1 ; 3 6\n1 2 ; 5 5\n0 2 ; 4 7\n0 1 2 ; 6 8\n2 3 ; 11 13\n';
  same(file, undefined, [[[5, 19 / 3], [11, 19 / 3]], [[11, 13]], []]);
  same(file, { degree: 1 }, [[[5, 29 / 3]], [[8, 29 / 3]], []]);
  same('--datatype bifiltration\n--xbins 2\n--ybins 2\n0 ; 1 0 0 2\n1 ; 0 1\n0 1 ; 3 4 7 1\n', undefined, [
    [[3.5, 2], [3.5, 2]],
    [[3.5, 4], [7, 2]],
    [[7, 4]]
  ]);
});

test('B5: a grade equal to a grid value in decimal is rounded to it', () => {
  // 0.1, 0.2, 0.3 over [0, 0.3]: the double of 0.3 / 3 is below 0.1.
  same('--datatype points_fn\n--xbins 3\n0 0.1 0.2 0.3\n0 0\n1 0\n3 0\n6 0\n', undefined, [
    [[0.1, 0], [0.1, 0], [0.2, 0], [0.3, 0]],
    [[0.1, 1], [0.2, 2], [0.3, 3]],
    []
  ]);
  same('--datatype metric_fn\n--ybins 3\n0 0 0 0\n0.1 0.3 0.6\n0.2 0.5\n0.3\n', undefined, [[[0, 0.2], [0, 0.2]], [[0, 0.4]], []]);
});

test('E1: an empty bifiltration is the zero module', () => {
  const r = parseRivetInput('--datatype bifiltration\n--xlabel a\n');
  assert.equal(r.bifiltration.dims.length, 0);
  assert.deepEqual(Array.from(r.bifiltration.offsets), [0]);
  for (const text of ['--datatype bifiltration\n', '--datatype bifiltration\n--xbins 2\n', '--datatype firep\n0 0 0\n']) {
    for (const opts of [undefined, { degree: 1 }]) {
      const p = rivetPresentation(text, opts);
      assert.equal(p.xs.length + p.ys.length + p.generators.length + p.relations.length + p.rows.length, 0, text);
      assert.deepEqual(Array.from(p.offsets), [0], text);
    }
  }
});
