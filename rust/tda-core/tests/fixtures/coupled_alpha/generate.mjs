// Records cases.txt for rust/tda-core/tests/coupled_alpha.rs and
// test/coupled_alpha_fixtures.test.mjs: coupled alpha complexes built through
// the public API of @topolab/tda-wasm 0.3 by the C++ builder that the Rust
// port replaces (archive/cpp:test/native/coupled_alpha_2d.hpp at c1dc2de7;
// test/native from the port, archive/cpp since 2026-10-16), which computed in
// binary128 `long double`.
//
//   node rust/tda-core/tests/fixtures/coupled_alpha/generate.mjs [path/to/dist] ["<what was built>"]
//
// dist defaults to the checkout's dist/. Every input comes from a seeded
// generator or is written out here, so a run on the same build writes the
// same file.
//
// Per case: the call (`points`, `colors`, `cutoff`, `maxdim`) and either the
// complex as coupledAlphaComplex returned it (`vertices`, `offsets`,
// `values`: the documented order, vertex lists increasing) or the refusal
// (`error <JavaScript error type> <message>`). Doubles are written as their
// 16 hexadecimal bit digits (big-endian), so every bit survives and -0 is -0.
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url));
const checkout = resolve(here, '..', '..', '..', '..', '..');
const distDir = resolve(process.argv[2] ?? join(checkout, 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const api = await import(join(distDir, 'index.js'));
const buildInfo = JSON.parse(readFileSync(join(distDir, 'build_info.json'), 'utf8'));
await api.load();

const FORMAT = 'tda-wasm coupled alpha fixtures, format 1';

const view = new DataView(new ArrayBuffer(8));
function hex(x) {
  view.setFloat64(0, x);
  return view.getBigUint64(0).toString(16).padStart(16, '0');
}

// ---- a seeded generator (mulberry32) ----------------------------------------

function rng(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** The double `ulps` units in the last place away from x (finite, nonzero x). */
function nudge(x, ulps) {
  view.setFloat64(0, x);
  view.setBigInt64(0, view.getBigInt64(0) + BigInt(ulps));
  return view.getFloat64(0);
}

// ---- cases --------------------------------------------------------------------

const cases = [];
const add = (name, how, points, colors, cutoff = Infinity, maxdim = 3) =>
  cases.push({ name, how, points, colors, cutoff, maxdim });

// Written out: the shapes of test/coupled_alpha.test.mjs and small classics.
add('ring_and_centre', 'four survivors on a square around one deleted centre', [1, 0, 0, 1, -1, 0, 0, -1, 0, 0], [0, 0, 0, 0, 1]);
add('ring_and_centre_dim2', 'the same, maxSimplexDim 2', [1, 0, 0, 1, -1, 0, 0, -1, 0, 0], [0, 0, 0, 0, 1], Infinity, 2);
add('equilateral_cut', 'an equilateral triangle, one colour, cutoff 0.3', [0, 0, 1, 0, 0.5, Math.sqrt(3) / 2], [0, 0, 0], 0.3, 2);
add('equilateral_two_colours', 'an equilateral triangle, colours 0 0 1', [0, 0, 1, 0, 0.5, Math.sqrt(3) / 2], [0, 0, 1]);
add('one_point', 'one point', [0.25, -3], [1]);
add('two_coincident_same', 'two coincident points of one colour', [1, 2, 1, 2], [0, 0]);
add('two_coincident_mixed', 'two coincident points of two colours', [1, 2, 1, 2], [0, 1]);
add('coincident_cutoff_zero', 'coincident points with cutoff 0', [1, 2, 1, 2, 3, 4], [0, 1, 0], 0);
add('negative_zero', 'coordinates -0 and +0', [-0, 0, 0, -0, 1, 1], [0, 1, 0]);
add('collinear', 'five collinear points', [0, 0, 1, 1, 2, 2, 3, 3, 4, 4], [0, 1, 0, 1, 0]);
add('square_grid', '3 x 3 integer grid, alternating colours', [0, 0, 1, 0, 2, 0, 0, 1, 1, 1, 2, 1, 0, 2, 1, 2, 2, 2], [0, 1, 0, 1, 0, 1, 0, 1, 0]);
add('cocircular', 'eight points on the unit circle', Array.from({ length: 16 }, (_, k) => (k % 2 ? Math.sin : Math.cos)(Math.PI * Math.floor(k / 2) / 4)), [0, 1, 0, 1, 0, 1, 0, 1]);
{
  // Two hexagon rings, as the research configuration.
  const pts = [];
  for (let i = 0; i < 12; i++) {
    const t = (i % 6) * Math.PI / 3 + (i >= 6 ? Math.PI / 6 : 0);
    const r = i >= 6 ? 2 : 1;
    pts.push(r * Math.cos(t), r * Math.sin(t));
  }
  add('hexagons', 'two hexagon rings, inner deleted', pts, [1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0]);
  add('hexagons_dim1', 'two hexagon rings, maxSimplexDim 1', pts, [1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0], Infinity, 1);
  add('hexagons_dim0', 'two hexagon rings, maxSimplexDim 0', pts, [1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0], Infinity, 0);
}

// Seeded clouds.
const KINDS = ['uniform', 'scaled', 'grid', 'near_collinear', 'near_cocircular', 'near_duplicate', 'parallel_rows', 'clusters', 'translated', 'tiny'];
for (let k = 0; k < 60; k++) {
  const kind = KINDS[k % KINDS.length];
  const u = rng(1000 + k);
  const n = 2 + Math.floor(u() * 13); // 2..14
  const pts = [];
  for (let i = 0; i < n; i++) {
    const a = u(), b = u();
    switch (kind) {
      case 'uniform': pts.push(a, b); break;
      case 'scaled': { const s = 10 ** (Math.floor(u() * 61) - 30); pts.push(a * s, b * s); break; }
      case 'grid': pts.push(Math.floor(a * 4), Math.floor(b * 4)); break;
      case 'near_collinear': pts.push(a, 0.5 * a + 10 ** -(4 + Math.floor(u() * 12)) * (b - 0.5)); break;
      case 'near_cocircular': { const t = 2 * Math.PI * a; const r = 1 + 1e-9 * (b - 0.5); pts.push(r * Math.cos(t), r * Math.sin(t)); break; }
      case 'near_duplicate':
        if (i > 0 && u() < 0.5) { const j = Math.floor(u() * i); pts.push(nudge(pts[2 * j] || 0.5, 1 + Math.floor(u() * 3)), pts[2 * j + 1]); }
        else pts.push(a, b);
        break;
      case 'parallel_rows': pts.push(Math.floor(a * 6) * 0.25, i % 3); break;
      case 'clusters': if (i < n / 2) pts.push(0.3 + 1e-7 * a, 0.6 + 1e-7 * b); else pts.push(100 * a, 100 * b); break;
      case 'translated': pts.push(1e8 + a, -1e8 + b); break;
      default: pts.push(1e-150 * a, 1e-150 * b);
    }
  }
  const colors = Array.from({ length: n }, () => (u() < 0.5 ? 0 : 1));
  const cutoff = k % 4 === 3 ? u() * 0.5 : Infinity;
  const maxdim = n <= 9 ? 3 : 2;
  add(`${kind}_${k}`, `${n} points, ${kind}, seed ${1000 + k}`, pts, colors, cutoff, maxdim);
}
{
  // The largest input: 24 points, dimension 3.
  const u = rng(4242);
  const pts = Array.from({ length: 48 }, () => u());
  add('uniform_24_dim3', '24 uniform points, dimension 3', pts, Array.from({ length: 24 }, (_, i) => i % 2));
}

// Refusals: the engine's own (a squared birth beyond the double range) and
// the TypeScript checks in front of it.
add('birth_overflow', 'span 2e300: the edge birth exceeds the double range', [-1e300, 0, 1e300, 0], [0, 0]);
add('birth_overflow_cut', 'span 2e300 with cutoff 1: no overflow is reached', [-1e300, 0, 1e300, 0], [0, 0], 1);
add('too_many_points', '25 points', Array.from({ length: 50 }, (_, i) => i), Array(25).fill(0));
add('colour_half', 'a colour 0.5', [0, 0, 1, 0], [0, 0.5]);
add('negative_cutoff', 'cutoff -1', [0, 0, 1, 0], [0, 1], -1);
add('dim_four', 'maxSimplexDim 4', [0, 0, 1, 0], [0, 1], Infinity, 4);
add('nan_coordinate', 'a NaN coordinate', [0, NaN, 1, 0], [0, 1]);
add('no_points', 'no points', [], []);

// ---- record -------------------------------------------------------------------

const lines = [
  FORMAT,
  '# Recorded by rust/tda-core/tests/fixtures/coupled_alpha/generate.mjs (see README.md).',
  `# build: ${builtFrom}`,
  `# emscripten ${buildInfo.emscripten}, ${buildInfo.rust}, build mode ${buildInfo.build_mode}, node ${process.version}`,
];
let simplices = 0, refusals = 0;
for (const c of cases) {
  lines.push(`case ${c.name}`, `how ${c.how}`);
  lines.push(['points', ...c.points.map(hex)].join(' '));
  lines.push(['colors', ...c.colors].join(' '));
  lines.push(`cutoff ${hex(c.cutoff)}`, `maxdim ${c.maxdim}`);
  try {
    const out = api.coupledAlphaComplex({ coords: Float64Array.from(c.points), d: 2 }, { colors: c.colors, maxSquaredRadius: c.cutoff, maxSimplexDim: c.maxdim });
    assert.equal(out.scale, 'squaredRadius');
    lines.push(['vertices', ...out.vertices].join(' '));
    lines.push(['offsets', ...out.offsets].join(' '));
    lines.push(['values', ...Array.from(out.filtrations, hex)].join(' '));
    simplices += out.filtrations.length;
  } catch (e) {
    assert.ok(e instanceof Error, String(e));
    assert.ok(!/\n/.test(e.message));
    lines.push(`error ${e.constructor.name} ${e.message}`);
    refusals++;
  }
  lines.push('end');
}
writeFileSync(join(here, 'cases.txt'), lines.join('\n') + '\n');
console.log(`${cases.length} cases, ${simplices} simplices, ${refusals} refusals`);
