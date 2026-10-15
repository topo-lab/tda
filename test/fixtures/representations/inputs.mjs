// Inputs of the representations oracle (record.mjs, test/representations_oracle.test.mjs):
// persistenceLandscape, persistenceImage, bettiNumbers and bettiCurve through
// the public API.
//
// Deterministic on every Node: the random values come from mulberry32 and are
// combined with + - * / only (no Math.log, Math.exp or `**`, which V8 does not
// round the same way in every version; see ../frozen_math/f64.mjs).
//
// Each list is the failure list of test/representations_oracle.test.mjs, one
// group per way a port could differ from the engine it replaces:
//   - landscapes: levels 1..4 (and the paths above 16 levels), grids of 1, 2,
//     17 and 1,910 points sorted and shuffled, with repeated points, diagrams
//     of 0, 1, 10, 30 and 30,000 pairs, plain, with infinite deaths, with
//     zero-length pairs, with tied births and deaths on the grid itself;
//   - images: 1x1 to 65x65 and non-square pixel grids, bounds 'auto' and
//     explicit (the docs' [0, 1]^2 and an off-centre box), weight powers
//     0, 0.5, 1, 2, -1, 3, sigmas from 1e-300 to 10, the same diagrams;
//   - Betti numbers and curves: empty diagrams and dimensions, essential pairs
//     (born at -Infinity, at Infinity), t at every birth and death, at
//     +-Infinity and +-0, grids sorted, shuffled, repeated and empty;
//   - every argument error, with its class and exact message.
import { createHash } from 'node:crypto';
import { hexBits } from '../alpha_oracle/digest.mjs';

export const GENERATOR_VERSION = 1;

function mulberry32(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** n pairs [birth, death, ...]: births in [0, 0.9), persistence u^2 * 0.6 + 1e-4 (positive). */
function plain(seed, n) {
  const r = mulberry32(seed);
  const out = new Float64Array(2 * n);
  for (let i = 0; i < n; i++) {
    const b = r() * 0.9;
    const u = r();
    out[2 * i] = b;
    out[2 * i + 1] = b + u * u * 0.6 + 1e-4;
  }
  return out;
}

/** `plain`, every 7th death Infinity. */
function withInfinity(seed, n) {
  const out = plain(seed, n);
  for (let i = 0; i < n; i += 7) out[2 * i + 1] = Infinity;
  return out;
}

/** `plain`, every 5th pair of length zero (death = birth). */
function withZeroLength(seed, n) {
  const out = plain(seed, n);
  for (let i = 0; i < n; i += 5) out[2 * i + 1] = out[2 * i];
  return out;
}

/** Births on multiples of 1/8 and deaths on multiples of 1/16: equal births, identical pairs, ends on the tie grid. */
function ties(seed, n) {
  const r = mulberry32(seed);
  const out = new Float64Array(2 * n);
  for (let i = 0; i < n; i++) {
    const b = Math.floor(r() * 8) / 8;
    out[2 * i] = b;
    out[2 * i + 1] = b + (1 + Math.floor(r() * 8)) / 16;
  }
  return out;
}

function linspace(a, b, g) {
  const out = new Float64Array(g);
  for (let i = 0; i < g; i++) out[i] = g === 1 ? a : a + ((b - a) * i) / (g - 1);
  return out;
}

/** A deterministic permutation of `xs` (Fisher-Yates on mulberry32). */
function shuffled(xs, seed) {
  const r = mulberry32(seed);
  const out = Float64Array.from(xs);
  for (let i = out.length - 1; i > 0; i--) {
    const j = Math.floor(r() * (i + 1));
    const t = out[i];
    out[i] = out[j];
    out[j] = t;
  }
  return out;
}

/** The diagrams shared by landscapes and images: [name, pairs]. */
function diagrams(sizes) {
  const out = [];
  for (const n of sizes) out.push([`${n} pairs`, plain(1000 + n, n)]);
  for (const n of sizes.filter((n) => n > 0)) {
    out.push([`${n} pairs with Infinity`, withInfinity(2000 + n, n)]);
    out.push([`${n} pairs with zero-length`, withZeroLength(3000 + n, n)]);
    out.push([`${n} tied pairs`, ties(4000 + n, n)]);
  }
  return out;
}

const GRID_SIZES = [1, 2, 17, 1910];

/** The grids of the landscapes: [name, grid]. */
function landscapeGrids() {
  const out = [];
  for (const g of GRID_SIZES) {
    const sorted = linspace(-0.1, 1.1, g);
    out.push([`grid ${g}`, sorted]);
    if (g > 1) out.push([`grid ${g} shuffled`, shuffled(sorted, 77 + g)]);
  }
  // Every multiple of 1/16 in [-1/16, 2]: the tie diagrams' births and deaths exactly, each twice, shuffled.
  const onTies = new Float64Array(2 * 34);
  for (let i = 0; i < 34; i++) onTies[2 * i] = onTies[2 * i + 1] = (i - 1) / 16;
  out.push(['grid on the 1/16 ties, repeated, shuffled', shuffled(onTies, 5)]);
  out.push(['grid descending 17', linspace(1.1, -0.1, 17)]);
  return out;
}

export function landscapeCases() {
  const cases = [];
  const add = (name, pairs, layers, grid, form = 'flat') => cases.push({ name, pairs, layers, grid, form });
  for (const [dn, pairs] of diagrams([0, 1, 10, 30, 30000])) {
    for (const [gn, grid] of landscapeGrids()) add(`${dn}, ${gn}, layers 4`, pairs, 4, grid);
  }
  // Every layers value 1..4 returns exactly that many layers; number[] and Float64Array agree.
  const d30 = plain(1030, 30);
  for (const layers of [1, 2, 3]) add(`30 pairs, grid 17, layers ${layers}`, d30, layers, linspace(-0.1, 1.1, 17));
  add('30 pairs, grid 17, layers 4 [number[]]', Array.from(d30), 4, Array.from(linspace(-0.1, 1.1, 17)), 'array');
  // Levels past the per-point buffers (16) and past the number of pairs.
  add('30 pairs, grid 17 shuffled, layers 40', d30, 40, shuffled(linspace(-0.1, 1.1, 17), 9));
  add('30 tied pairs, grid on the ties, layers 33', ties(4030, 30), 33, landscapeGrids().at(-2)[1]);
  add('30000 pairs, grid 1910, layers 20', plain(31000, 30000), 20, linspace(-0.1, 1.1, 1910));
  // Magnitudes and signs.
  add('signed zeros', Float64Array.of(-0, 1, -1, 0, 0, 2, -0, -0), 2, Float64Array.of(-0, 0, 1e-300, -1e-300, 0.5));
  add('huge values (d - b overflows)', Float64Array.of(-1.7e308, 1.7e308, -1e308, 1e308), 2, Float64Array.of(-1e308, 0, 1e308, 1.6e308));
  add('subnormal gaps', Float64Array.of(0, 1e-323, 0, 5e-324, 5e-324, 2e-323), 3, Float64Array.of(5e-324, 1e-323, 1.5e-323, 0));
  add('essential only', Float64Array.of(0, Infinity, 0.5, Infinity), 2, Float64Array.of(0, 0.5, 1, 100));
  return cases;
}

/** Image options: [name, opts]. */
const IMAGE_OPTIONS = [
  ['1x1', { resolution: 1 }],
  ['1x65', { resolution: [1, 65] }],
  ['65x1', { resolution: [65, 1] }],
  ['2x3, explicit off-centre bounds', { resolution: [2, 3], bounds: { birthMin: -0.5, birthMax: 2, persMin: 0.1, persMax: 0.4 } }],
  ['17x17, sigma 0.05', { resolution: 17, sigma: 0.05 }],
  ['65x65, [0,1]^2, sigma 0.05', { resolution: 65, sigma: 0.05, bounds: { birthMin: 0, birthMax: 1, persMin: 0, persMax: 1 } }],
  ['20x20, weightPower 0', { resolution: 20, weightPower: 0 }],
  ['20x20, weightPower 2, sigma 0.01', { resolution: [20, 20], weightPower: 2, sigma: 0.01 }],
  ['7x5, weightPower -1, sigma 1', { resolution: [7, 5], weightPower: -1, sigma: 1 }],
  ['9x9, weightPower 0.5, explicit bounds', { resolution: 9, weightPower: 0.5, bounds: { birthMin: 0, birthMax: 1, persMin: 0, persMax: 1 } }],
  ['3x4, weightPower 3, sigma 10', { resolution: [3, 4], weightPower: 3, sigma: 10 }],
  ['3x4, sigma 1e-300', { resolution: [3, 4], sigma: 1e-300 }],
];

export function imageCases() {
  const cases = [];
  const add = (name, pairs, opts, form = 'flat') => cases.push({ name, pairs, opts, form });
  for (const [dn, pairs] of diagrams([1, 10, 30])) {
    // 'auto' needs a finite pair (refused otherwise: errorCases).
    const finite = pairs.some((x, i) => i % 2 === 1 && x !== Infinity);
    for (const [on, opts] of IMAGE_OPTIONS) if (finite || opts.bounds) add(`${dn}, ${on}`, pairs, opts);
  }
  const box = { birthMin: 0, birthMax: 1, persMin: 0, persMax: 1 };
  // No pair at all (explicit bounds), 3,000 and 30,000 pairs.
  add('0 pairs, 4x4, explicit bounds', new Float64Array(0), { resolution: 4, bounds: box });
  for (const [on, opts] of IMAGE_OPTIONS.slice(0, 7)) add(`3000 pairs, ${on}`, plain(5003, 3000), opts);
  add('30000 pairs, 65x65, [0,1]^2, sigma 0.05', plain(31000, 30000), IMAGE_OPTIONS[5][1]);
  add('30000 pairs with Infinity, 1x1', withInfinity(32000, 30000), { resolution: 1 });
  // 'auto' bounds: one birth (range below 1e-10), zero persistence only, negative and signed-zero births.
  add('auto: every birth equal', Float64Array.of(0.3, 0.5, 0.3, 0.9, 0.3, Infinity), { resolution: [3, 5] });
  add('auto: births 1e-11 apart', Float64Array.of(0.3, 0.5, 0.3 + 1e-11, 0.9), { resolution: [3, 5] });
  add('auto: zero persistence only', Float64Array.of(0.2, 0.2, 0.7, 0.7), { resolution: [4, 2] });
  add('auto: negative and signed-zero births', Float64Array.of(-0, 0.5, -2, -1, 0, 0.25, -0.5, Infinity), { resolution: 6 });
  add('auto: one pair, number[]', [0.25, 0.75], { resolution: [2, 2] }, 'array');
  // A birth range below 1e-10 near 1e300: centre - 0.5 and centre + 0.5 round to the centre (an empty range, drawn as it is).
  add('auto: births at 1e300', Float64Array.of(1e300, 1e300 + 1e284, 1e300, Infinity), { resolution: [2, 3] });
  add('huge persistence (weight overflows)', Float64Array.of(0, 1e300, 0, 0.5), { resolution: 3, weightPower: 2, bounds: box });
  return cases;
}

/** A diagram with `dims` dimensions of random pairs (ties on 1/16, every 9th essential, some zero-length). */
function bettiDiagram(seed, dims, n) {
  const r = mulberry32(seed);
  const pairs = [];
  for (let k = 0; k < dims; k++) {
    const m = Math.floor(n / dims);
    const a = new Float64Array(2 * m);
    for (let i = 0; i < m; i++) {
      const b = Math.floor(r() * 16) / 16;
      const len = Math.floor(r() * 9) / 16;
      a[2 * i] = b;
      a[2 * i + 1] = i % 9 === 0 ? Infinity : b + len;
    }
    pairs.push(a);
  }
  return { pairs, scale: 'value', coeff: 2 };
}

const D = (...dims) => ({ pairs: dims.map((d) => Float64Array.from(d)), scale: 'value', coeff: 2 });

/** The Betti diagrams: [name, diagram]. */
function bettiDiagrams() {
  return [
    ['no dimension', D()],
    ['one empty dimension', D([])],
    ['two empty dimensions', D([], [])],
    ['one finite pair', D([0, 1])],
    ['essential and finite', D([0, 1, 0, Infinity], [0.5, 2])],
    ['born at Infinity', D([0, Infinity, Infinity, Infinity])],
    ['born at -Infinity', D([-Infinity, 0, -Infinity, Infinity], [-Infinity, -Infinity])],
    ['signed zeros', D([-0, 0, 0, 1, -0, Infinity], [-1, -0])],
    ['duplicate pairs', D([0, 1, 0, 1, 0, 1, 0.5, 1], [1, 1, 1, 2])],
    ['10 pairs, 2 dimensions', bettiDiagram(10, 2, 10)],
    ['30 pairs, 3 dimensions', bettiDiagram(30, 3, 30)],
    ['30000 pairs, 3 dimensions', bettiDiagram(30000, 3, 30000)],
  ];
}

/** Every birth and death of a diagram, sorted and distinct. */
function ends(diagram) {
  const s = new Set();
  for (const p of diagram.pairs) for (const x of p) s.add(x);
  return Float64Array.from(s).sort();
}

export function bettiNumbersCases() {
  const cases = [];
  for (const [dn, diagram] of bettiDiagrams()) {
    let ts = [...ends(diagram), -Infinity, Infinity, -0, 0, 0.3, 1e308, -1e-300];
    if (ts.length > 60) ts = ts.filter((_, i) => i % Math.ceil(ts.length / 60) === 0).concat([-Infinity, Infinity, -0, 0]);
    ts.forEach((t, i) => cases.push({ name: `${dn}, t #${i} = ${Object.is(t, -0) ? '-0' : t}`, diagram, t }));
  }
  return cases;
}

export function bettiCurveCases() {
  const cases = [];
  for (const [dn, diagram] of bettiDiagrams()) {
    const e = ends(diagram);
    cases.push({ name: `${dn}, grid of the ends`, diagram, grid: e });
    cases.push({ name: `${dn}, grid of the ends, shuffled and repeated`, diagram, grid: shuffled(Float64Array.from([...e, ...e]), 3) });
    cases.push({ name: `${dn}, empty grid`, diagram, grid: new Float64Array(0) });
    cases.push({ name: `${dn}, grid with +-Infinity and +-0`, diagram, grid: Float64Array.of(Infinity, -0, 0.5, -Infinity, 0, 1) });
  }
  for (const g of GRID_SIZES) {
    const grid = linspace(-0.1, 1.6, g);
    cases.push({ name: `30000 pairs, 3 dimensions, grid ${g}`, diagram: bettiDiagrams().at(-1)[1], grid });
    cases.push({ name: `30000 pairs, 3 dimensions, grid ${g} shuffled`, diagram: bettiDiagrams().at(-1)[1], grid: shuffled(grid, 11 + g) });
  }
  cases.push({ name: 'one finite pair, number[] grid', diagram: D([0, 1]), grid: [1, 0, 0.5, 1, 0] });
  return cases;
}

/** Calls that must be refused: [name, run(api)]. */
export function errorCases() {
  const ok = [0, 1, 0.2, 0.5];
  const L = (pairs, opts) => (t) => t.persistenceLandscape(pairs, opts);
  const I = (pairs, opts) => (t) => t.persistenceImage(pairs, opts);
  const N = (diagram, x) => (t) => t.bettiNumbers(diagram, x);
  const C = (diagram, grid) => (t) => t.bettiCurve(diagram, grid);
  const bad = [[NaN, 1], [Infinity, Infinity], [-Infinity, 1], [1, 0.5], [0, NaN], [0, -Infinity]];
  const good = D([0, 1]);
  return [
    // persistenceLandscape
    ['landscape: pairs null', L(null, { grid: [0.5] })],
    ['landscape: pairs a string', L('x', { grid: [0.5] })],
    ['landscape: pairs a Float32Array', L(Float32Array.of(0, 1), { grid: [0.5] })],
    ['landscape: a string in the pairs', L([0, '1'], { grid: [0.5] })],
    ['landscape: odd length', L([0, 1, 2], { grid: [0.5] })],
    ...bad.map(([b, d]) => [`landscape: pair (${b}, ${d})`, L([0, 1, b, d], { grid: [0.5] })]),
    ['landscape: opts missing', L(ok, undefined)],
    ['landscape: opts null', L(ok, null)],
    ['landscape: opts an array', L(ok, [])],
    ['landscape: grid missing', L(ok, {})],
    ['landscape: grid a number', L(ok, { grid: 0.5 })],
    ['landscape: grid NaN', L(ok, { grid: [0, NaN] })],
    ['landscape: grid Infinity', L(ok, { grid: [Infinity] })],
    ['landscape: grid -Infinity', L(ok, { grid: [-Infinity] })],
    ['landscape: grid string', L(ok, { grid: ['0'] })],
    ...[0, -1, 1.5, NaN, Infinity, 2 ** 31, '2'].map((layers) => [`landscape: layers ${String(layers)}`, L(ok, { grid: [0.5], layers })]),
    ['landscape: layers x grid above 2^27', L(ok, { grid: new Float64Array(2 ** 20), layers: 129 })],
    ['landscape: bad pair before bad grid before bad layers', L([1, 0], { grid: [NaN], layers: 0 })],
    ['landscape: bad grid before bad layers', L(ok, { grid: [NaN], layers: 0 })],
    // persistenceImage
    ['image: pairs null', I(null, { resolution: 2 })],
    ['image: odd length', I([0], { resolution: 2 })],
    ...bad.map(([b, d]) => [`image: pair (${b}, ${d})`, I([0, 1, b, d], { resolution: 2 })]),
    ['image: opts null', I(ok, null)],
    ['image: resolution missing', I(ok, {})],
    ...[0, -1, 1.5, NaN, Infinity, 2 ** 31, '2'].map((resolution) => [`image: resolution ${String(resolution)}`, I(ok, { resolution })]),
    ['image: resolution [2]', I(ok, { resolution: [2] })],
    ['image: resolution [2, 0]', I(ok, { resolution: [2, 0] })],
    ['image: resolution [1.5, 2]', I(ok, { resolution: [1.5, 2] })],
    ['image: resolution [2, NaN]', I(ok, { resolution: [2, NaN] })],
    ['image: resolution above 2^27 pixels', I(ok, { resolution: [2 ** 14, 2 ** 14] })],
    ['image: bounds a string', I(ok, { resolution: 2, bounds: 'manual' })],
    ['image: bounds null', I(ok, { resolution: 2, bounds: null })],
    ['image: bounds NaN', I(ok, { resolution: 2, bounds: { birthMin: NaN, birthMax: 1, persMin: 0, persMax: 1 } })],
    ['image: bounds persMax missing', I(ok, { resolution: 2, bounds: { birthMin: 0, birthMax: 1, persMin: 0 } })],
    ['image: bounds inverted birth', I(ok, { resolution: 2, bounds: { birthMin: 2, birthMax: 1, persMin: 0, persMax: 1 } })],
    ['image: bounds empty persistence', I(ok, { resolution: 2, bounds: { birthMin: 0, birthMax: 1, persMin: 1, persMax: 1 } })],
    ['image: auto with essential pairs only', I([0, Infinity], { resolution: 2 })],
    ['image: auto with no pair', I([], { resolution: 2, bounds: 'auto' })],
    ...[0, -1, NaN, Infinity, '1'].map((sigma) => [`image: sigma ${String(sigma)}`, I(ok, { resolution: 2, sigma })]),
    ...[NaN, Infinity, -Infinity, '1'].map((weightPower) => [`image: weightPower ${String(weightPower)}`, I(ok, { resolution: 2, weightPower })]),
    // bettiNumbers / bettiCurve
    ['betti: diagram null', N(null, 0)],
    ['betti: diagram without pairs', N({}, 0)],
    ['betti: a dimension a string', N({ pairs: ['x'] }, 0)],
    ['betti: odd length', N(D([0, 1, 2]), 0)],
    ['betti: NaN birth', N(D([NaN, 1]), 0)],
    ['betti: death before birth', N(D([], [1, 0]), 0)],
    ['betti: t a string', N(good, '1')],
    ['betti: t NaN', N(good, NaN)],
    ['betti curve: diagram null', C(null, [0])],
    ['betti curve: grid a string', C(good, 'x')],
    ['betti curve: grid NaN', C(good, [0, NaN])],
    ['betti curve: grid with a string', C(good, [0, '1'])],
    ['betti curve: bad diagram before bad grid', C(D([1, 0]), [NaN])],
  ];
}

/** The Float64Array of the values, NaN canonical, as the oracle keeps it: bits up to 128 values, else a digest. */
export function summary(values) {
  const out = { length: values.length };
  const f = Float64Array.from(values);
  if (f.length <= 128) {
    out.bits = hexBits(f);
  } else {
    const h = hexBits(f);
    out.sha256 = createHash('sha256').update(h.join('')).digest('hex');
    out.head = h.slice(0, 8);
    out.tail = h.slice(-8);
  }
  return out;
}

/** Betti counts as the oracle keeps them: values up to 256, else a digest. */
export function countSummary(values) {
  const out = { length: values.length };
  if (values.length <= 256) out.values = Array.from(values);
  else out.sha256 = createHash('sha256').update(Buffer.from(Uint32Array.from(values).buffer)).digest('hex');
  return out;
}

/** What a call throws, as { name, message }, or null. */
export function outcome(f) {
  try {
    f();
    return null;
  } catch (e) {
    return { name: e.name, message: e.message };
  }
}

/** Each kind of result reduced to what the oracle keeps. */
export const record = {
  landscape: (t, c) => {
    const layers = t.persistenceLandscape(c.pairs, { grid: c.grid, layers: c.layers });
    return { layers: layers.length, types: [...new Set(layers.map((l) => l.constructor.name))], values: layers.map(summary) };
  },
  image: (t, c) => {
    const im = t.persistenceImage(c.pairs, c.opts);
    const { birthMin, birthMax, persMin, persMax } = im.bounds;
    return {
      type: im.values.constructor.name,
      shape: im.shape,
      bounds: hexBits(Float64Array.of(birthMin, birthMax, persMin, persMax)),
      boundsKeys: Object.keys(im.bounds),
      values: summary(im.values),
    };
  },
  bettiNumbers: (t, c) => {
    const b = t.bettiNumbers(c.diagram, c.t);
    return { type: b.constructor.name, ...countSummary(b) };
  },
  bettiCurve: (t, c) => {
    const curves = t.bettiCurve(c.diagram, c.grid);
    return { curves: curves.length, types: [...new Set(curves.map((x) => x.constructor.name))], values: curves.map(countSummary) };
  },
};

/** Every case of every function: [kind, case]. */
export function allCases() {
  return [
    ...landscapeCases().map((c) => ['landscape', c]),
    ...imageCases().map((c) => ['image', c]),
    ...bettiNumbersCases().map((c) => ['bettiNumbers', c]),
    ...bettiCurveCases().map((c) => ['bettiCurve', c]),
  ];
}
