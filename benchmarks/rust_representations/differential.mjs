// WebAssembly differential test: the package before the Rust port (a build
// of main at 0657e6e6) against this checkout's, through the public API, on
// random cases of persistenceLandscape, persistenceImage, bettiNumbers and
// bettiCurve. Every value is compared bit for bit (NaN with NaN: wasm leaves
// a computed NaN's sign to the host), every count exactly, and a refusal
// must be the same class and message. See README.md.
//
//   node benchmarks/rust_representations/differential.mjs <before/dist> <after/dist> [cases] [seed]
import { pathToFileURL } from 'node:url';
import { join, resolve } from 'node:path';

const [beforeDir, afterDir] = process.argv.slice(2, 4).map((d) => resolve(d));
const CASES = Number(process.argv[4] ?? 100000);
const SEED = Number(process.argv[5] ?? 0x5eed);
const before = await import(pathToFileURL(join(beforeDir, 'index.js')).href);
const after = await import(pathToFileURL(join(afterDir, 'index.js')).href);
await before.load();
await after.load();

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
const rand = mulberry32(SEED);
const below = (n) => Math.floor(rand() * n);

/** A value of one of several kinds: plain, on a tie grid, signed zero, huge, tiny, wide. */
function value(style) {
  switch (style) {
    case 0: return rand() * 1.2 - 0.1;
    case 1: return below(17) / 16;
    case 2: return below(2) ? -0 : 0;
    case 3: return (rand() * 2 - 1) * 1e300;
    case 4: return (rand() * 2 - 1) * 1e-300;
    default: return (rand() * 2 - 1) * 1e3;
  }
}

/** n pairs [birth, death, ...] the landscape and the image read. */
function pairs(n) {
  const style = below(6);
  const out = new Float64Array(2 * n);
  for (let j = 0; j < n; j++) {
    const b = below(10) === 0 ? value(below(6)) : value(style);
    let d;
    const k = below(12);
    if (k === 0) d = Infinity;
    else if (k === 1) d = b;
    else {
      const e = value(style);
      d = e >= b ? e : b + (b - e);
      if (!(d >= b)) d = Infinity;
    }
    out[2 * j] = b;
    out[2 * j + 1] = d;
  }
  return out;
}

const bitsEqual = (a, b) => a.length === b.length && a.every((x, i) => Object.is(x, b[i]) || (Number.isNaN(x) && Number.isNaN(b[i])));

function run(f) {
  try {
    return { ok: f() };
  } catch (e) {
    return { error: `${e.name}: ${e.message}` };
  }
}

function same(x, y) {
  if ('error' in x || 'error' in y) return x.error === y.error;
  const a = x.ok;
  const b = y.ok;
  if (Array.isArray(a)) return Array.isArray(b) && a.length === b.length && a.every((v, i) => v.constructor === b[i].constructor && bitsEqual(v, b[i]));
  if (a instanceof Uint32Array) return b instanceof Uint32Array && bitsEqual(a, b);
  return a.values.constructor === b.values.constructor && bitsEqual(a.values, b.values) && JSON.stringify(a.shape) === JSON.stringify(b.shape)
    && bitsEqual(Object.values(a.bounds), Object.values(b.bounds)) && JSON.stringify(Object.keys(a.bounds)) === JSON.stringify(Object.keys(b.bounds));
}

const tally = {};
function check(kind, call) {
  const t = (tally[kind] ??= { cases: 0, refused: 0, mismatches: 0 });
  const x = run(() => call(before));
  const y = run(() => call(after));
  t.cases++;
  if ('error' in x) t.refused++;
  if (!same(x, y)) {
    t.mismatches++;
    if (t.mismatches <= 5) console.error(kind, JSON.stringify(x).slice(0, 200), JSON.stringify(y).slice(0, 200));
  }
}

const SIGMAS = [0.1, 0.05, 0.01, 1, 10, 1e-3, 1e-150, 1e-300, 5e-324, 1e150];
const POWERS = [1, 0, 2, 0.5, -1, 3, 40, -40];

for (let c = 0; c < CASES; c++) {
  // landscape
  {
    const n = below(8) === 0 ? below(400) : below(40);
    const p = pairs(n);
    const g = below(6) === 0 ? below(300) : below(24);
    const style = below(6);
    let grid = Float64Array.from({ length: g }, () => (below(4) === 0 && n > 0 ? p[2 * below(n)] : value(style)));
    grid = grid.map((x) => (Number.isFinite(x) ? x : 0.5));
    if (below(3) === 0) grid.sort();
    const layers = 1 + below(below(4) === 0 ? 40 : 5);
    check('landscape', (t) => t.persistenceLandscape(p, { grid, layers }));
  }
  // image
  {
    const n = below(10) === 0 ? below(300) : below(30);
    const p = pairs(n);
    const resolution = [1 + below(below(8) === 0 ? 65 : 9), 1 + below(below(8) === 0 ? 65 : 9)];
    const b0 = value(below(6));
    const p0 = value(below(6));
    let b1 = b0 + (below(2) ? rand() * 2 + 1e-9 : 2 ** -below(60) * (1 + rand()));
    let p1 = p0 + (below(2) ? rand() * 2 + 1e-9 : 2 ** -below(60) * (1 + rand()));
    if (!(b1 > b0)) b1 = b0 + Math.abs(b0) + 1;
    if (!(p1 > p0)) p1 = p0 + Math.abs(p0) + 1;
    const opts = {
      resolution,
      bounds: below(3) === 0 ? 'auto' : { birthMin: b0, birthMax: b1, persMin: p0, persMax: p1 },
      sigma: below(2) ? SIGMAS[below(10)] : 2 ** (below(40) - 30) * (1 + rand()),
      weightPower: below(2) ? POWERS[below(8)] : rand() * 6 - 3,
    };
    check('image', (t) => t.persistenceImage(p, opts));
  }
  // Betti numbers and curves
  {
    const dims = below(4);
    const style = below(3) === 0 ? 1 : below(6);
    const diagram = {
      pairs: Array.from({ length: dims }, () => {
        const m = below(8) === 0 ? below(500) : below(20);
        const a = new Float64Array(2 * m);
        for (let j = 0; j < m; j++) {
          const b = below(20) === 0 ? [-Infinity, Infinity][below(2)] : value(style);
          let d = below(6) === 0 ? Infinity : value(style);
          if (!(d >= b)) d = below(2) ? b : Infinity;
          a[2 * j] = b;
          a[2 * j + 1] = d;
        }
        return a;
      }),
      scale: 'value',
      coeff: 2,
    };
    const ends = diagram.pairs.flatMap((a) => Array.from(a));
    const pick = () => (below(3) === 0 && ends.length ? ends[below(ends.length)] : below(10) === 0 ? [-Infinity, Infinity, -0, 0][below(4)] : value(style));
    const at = pick();
    check('bettiNumbers', (t) => t.bettiNumbers(diagram, at));
    const grid = Float64Array.from({ length: below(6) === 0 ? below(200) : below(20) }, pick);
    check('bettiCurve', (t) => t.bettiCurve(diagram, grid));
  }
}
console.log(JSON.stringify({ seed: SEED, casesPerFunction: CASES, ...tally }, null, 1));
process.exit(Object.values(tally).some((t) => t.mismatches > 0) ? 1 : 0);
