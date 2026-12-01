/**
 * Ladder filtrations for test/ladder.test.mjs and the ladder benchmark.
 *
 * - realizeModule: a CL(n) filtration whose H_1 is a given representation
 *   with {0,1} matrices (JS port of topolab_tda::ladder::models::realize_module). Each
 *   basis vector of each M_v is a triangle-boundary loop through a common base
 *   vertex, born at v; for each arrow u → v and basis vector e of M_u a disc,
 *   born at v, is attached along the closed walk that runs once around
 *   gen(u, e) and backwards once around each gen(v, i) with M(u→v)_{ie} = 1.
 *   H_1 of the result is the free module on the loops modulo the attaching
 *   chains, which is M (cellular homology), over every field.
 * - exampleXa / exampleXb: the two filtrations of arXiv:2310.03649 Example
 *   4.10 (Figure 14), columns r = 0, 1, √3, 2.
 * - twoCircles: a seeded point cloud of two noisy circles.
 */

/** Vertex [column, row] of CL(n) → grade entries. */
const entries = (col, row) => ({ lower: row === 1 ? col : 0, upper: col });

/**
 * @param {number} n ladder length
 * @param {number[]} dims dimension at vertex (row−1)·n + col−1
 * @param {{from:[number,number], to:[number,number], rows:number, cols:number, d:number[]}[]} arrows
 * @returns {{n:number, simplices:number[][], lower:number[], upper:number[]}}
 */
export function realizeModule(n, dims, arrows) {
  const simplices = [];
  const lower = [];
  const upper = [];
  const add = (s, [col, row]) => {
    simplices.push([...s].sort((a, b) => a - b));
    const e = entries(col, row);
    lower.push(e.lower);
    upper.push(e.upper);
  };
  let next = 1;
  add([0], [1, 1]);
  const gens = new Map();
  for (let row = 1; row <= 2; row++) {
    for (let col = 1; col <= n; col++) {
      const list = [];
      for (let k = 0; k < dims[(row - 1) * n + (col - 1)]; k++) {
        const [x, y] = [next, next + 1];
        next += 2;
        for (const s of [[x], [y], [0, x], [x, y], [0, y]]) add(s, [col, row]);
        list.push([x, y]);
      }
      gens.set(`${col},${row}`, list);
    }
  }
  for (const a of arrows) {
    const src = gens.get(`${a.from[0]},${a.from[1]}`);
    const dst = gens.get(`${a.to[0]},${a.to[1]}`);
    for (let e = 0; e < a.cols; e++) {
      const [x0, y0] = src[e];
      const path = [0, x0, y0, 0];
      for (let i = 0; i < a.rows; i++) {
        const v = a.d[i * a.cols + e];
        if (v === 1) {
          const [x, y] = dst[i];
          path.push(y, x, 0);
        } else if (v !== 0) throw new Error('realizeModule needs {0,1} matrices');
      }
      const k = path.length - 1;
      const ring = Array.from({ length: k }, (_, i) => next + i);
      const z = next + k;
      next += k + 1;
      for (const x of [...ring, z]) add([x], a.to);
      for (let i = 0; i < k; i++) {
        const [s0, s1] = [ring[i], ring[(i + 1) % k]];
        add([path[i], s0], a.to);
        add([path[i + 1], s0], a.to);
        add([s0, s1], a.to);
        add([z, s0], a.to);
      }
      for (let i = 0; i < k; i++) {
        const [s0, s1] = [ring[i], ring[(i + 1) % k]];
        add([path[i], path[i + 1], s0], a.to);
        add([path[i + 1], s0, s1], a.to);
        add([z, s0, s1], a.to);
      }
    }
  }
  return { n, simplices, lower, upper };
}

/** The arrows of a `topolab.cl4-courses.v1` nonIntervalModules entry. */
export function recordArrows(module) {
  const out = [];
  for (let r = 1; r <= 2; r++) {
    for (let c = 1; c < 4; c++) {
      const m = module.maps[`h${c},${r}`];
      out.push({ from: [c, r], to: [c + 1, r], rows: m.m, cols: m.n, d: m.d });
    }
  }
  for (let c = 1; c <= 4; c++) {
    const m = module.maps[`u${c}`];
    out.push({ from: [c, 1], to: [c, 2], rows: m.m, cols: m.n, d: m.d });
  }
  return out;
}

/**
 * A record module (CL(4)) restricted to the columns `first..4`, renumbered
 * from 1: `{ n, dims, arrows }` for realizeModule. Only meaningful when the
 * module is zero on the dropped columns (then it is the extension by zero of
 * the restriction).
 */
export function restrictRecordModule(module, first) {
  const n = 4 - first + 1;
  const old = (col, row) => module.dims[(row - 1) * 4 + (col - 1)];
  for (let c = 1; c < first; c++) {
    if (old(c, 1) !== 0 || old(c, 2) !== 0) throw new Error(`${module.name} is not zero on column ${c}`);
  }
  const dims = [];
  for (let row = 1; row <= 2; row++) for (let col = first; col <= 4; col++) dims.push(old(col, row));
  const arrows = [];
  for (let r = 1; r <= 2; r++) {
    for (let c = first; c < 4; c++) {
      const m = module.maps[`h${c},${r}`];
      arrows.push({ from: [c - first + 1, r], to: [c - first + 2, r], rows: m.m, cols: m.n, d: m.d });
    }
  }
  for (let c = first; c <= 4; c++) {
    const m = module.maps[`u${c}`];
    arrows.push({ from: [c - first + 1, 1], to: [c - first + 1, 2], rows: m.m, cols: m.n, d: m.d });
  }
  return { n, dims, arrows };
}

/** arXiv:2310.03649 Example 4.10, X_a: A B C E F = 0..4, F subdivides ECA. */
export function exampleXa() {
  return {
    n: 4,
    simplices: [
      [0], [1], [2], [3], [4],
      [3, 4], [2, 4], [0, 4],
      [2, 3], [0, 2], [1, 2], [0, 1], [0, 3],
      [2, 3, 4], [0, 2, 4], [0, 3, 4],
      [0, 1, 2],
    ],
    upper: [1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4],
    lower: [1, 1, 1, 0, 0, 0, 0, 0, 0, 3, 3, 3, 0, 0, 0, 0, 4],
  };
}

/** Example 4.10, X_b: A B C D E = 0..4, D subdivides ABC, ACE fills at r = 2. */
export function exampleXb() {
  return {
    n: 4,
    simplices: [
      [0], [1], [2], [3], [4],
      [2, 3], [0, 3], [1, 3],
      [1, 2], [0, 2], [2, 4], [0, 4], [0, 1],
      [0, 1, 3], [1, 2, 3], [0, 2, 3],
      [0, 2, 4], [0, 1, 2],
    ],
    upper: [1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4, 4],
    lower: [1, 1, 1, 0, 0, 0, 0, 0, 3, 3, 0, 0, 3, 0, 0, 0, 0, 4],
  };
}

/** Deterministic LCG (the generator of test/fixtures/zigzag_filtrations.mjs). */
export function lcg(seed) {
  let s = seed;
  return () => {
    s = (s * 9301 + 49297) % 233280;
    return s / 233280;
  };
}

/**
 * Two noisy circles: `big` points on a radius-1 circle at the origin and
 * `small` points on a radius-0.5 circle centred at (3, 0), jittered by
 * `noise`. Returns the points and a thinning mask that keeps every point of
 * the big circle except every `stride`-th one and drops the small circle's
 * points with probability `dropSmall`.
 */
export function twoCircles({ big = 24, small = 14, noise = 0.06, stride = 3, dropSmall = 0.6, seed = 7 } = {}) {
  const r = lcg(seed);
  const points = [];
  const keep = [];
  for (let i = 0; i < big; i++) {
    const t = (2 * Math.PI * i) / big;
    points.push([Math.cos(t) + noise * (r() - 0.5), Math.sin(t) + noise * (r() - 0.5)]);
    keep.push(i % stride !== 0);
  }
  for (let i = 0; i < small; i++) {
    const t = (2 * Math.PI * i) / small;
    points.push([3 + 0.5 * Math.cos(t) + noise * (r() - 0.5), 0.5 * Math.sin(t) + noise * (r() - 0.5)]);
    keep.push(r() >= dropSmall);
  }
  return { points, keep };
}
