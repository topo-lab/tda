// Independent checks of Vietoris-Rips persistence representatives (cycles and
// cocycles), shared by the oracle recorder (record.mjs) and the test
// (test/rips_representatives.test.mjs). Nothing here calls the engine: every
// check is plain arithmetic on the input (points or distance matrix) and on
// the returned chains, over Z/p.
//
// Conventions. A simplex is a list of vertex ids, ascending; it is oriented by
// that order, so the boundary of [v0 < ... < vk] is sum_i (-1)^i [.. ^vi ..]
// and the coboundary of a cochain f is (df)(t) = f(boundary of t). Its
// diameter is its longest edge; the complex at value t is every simplex of
// diameter <= t (K_t), K_<t the simplices of diameter < t. Edge lengths are
// computed exactly as the engine computes them (sum of squared coordinate
// differences in coordinate order, then sqrt; a distance matrix is read on
// its strict lower triangle), so diameters compare with ===.
//
// What a representative of the bar [b, d) in dimension k must satisfy, and
// where each condition is checked:
//
//   cycle z (homology)                       cocycle f (cohomology)
//   Z1 dz = 0 (k = 0: coefficients sum to 0)  C1 df = 0 on every (k+1)-simplex
//                                              of diameter < d (inside the
//                                              complex, for an essential bar)
//   Z2 every simplex has diameter <= b,       C2 every simplex has diameter in
//      and one has diameter exactly b             [b, d]; one has exactly b
//   Z3 born at b and alive until d:           C3 some (k+1)-simplex of diameter
//      z not in Z(K_<b) + B(K_<d)                 exactly d has df != 0 (it
//   Z4 dies at d: z in Z(K_<b) + B(K_d)           does not extend over the death)
//                                             C4 f restricted to K_b is not a
//                                                coboundary there (and not one
//                                                plus a cocycle of K_d)
//
// checkCycle does Z1, Z2 and the well-formedness of the chain; checkCocycle
// does C1, C2, C3. Z3 and Z4 are linear algebra (cycleBarsLinearAlgebra, for
// small inputs). The pairing <f, z> of a cocycle and a cycle of the same bar
// certifies Z3 for z (f vanishes on Z(K_<b) + B(K_<d) by C1 and C2) and C4
// for f (z is a cycle of K_b that is a boundary in K_d by Z1, Z2 and Z4); for
// several bars with the same (b, d) the matrix of pairings must be
// invertible, which makes each family independent (multiplicities).

/** Edge lengths of a point cloud or distance matrix, as an n x n table. */
export function edgeTable(input) {
  if (input.matrix) {
    const { matrix, n } = input;
    const len = new Float64Array(n * n);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < i; j++) {
        // The engine reads the strict lower triangle: row i > column j.
        const x = matrix[i * n + j];
        len[i * n + j] = x;
        len[j * n + i] = x;
      }
    }
    return { n, len };
  }
  const { points, dim } = input;
  const n = points.length / dim;
  const len = new Float64Array(n * n);
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      // The point with the smaller index is the first operand, as in GUDHI.
      let s = 0;
      for (let k = 0; k < dim; k++) {
        const diff = points[i * dim + k] - points[j * dim + k];
        s += diff * diff;
      }
      const x = Math.sqrt(s);
      len[i * n + j] = x;
      len[j * n + i] = x;
    }
  }
  return { n, len };
}

/**
 * The filtration of an input: edge lengths (optionally rounded, e.g.
 * Math.fround for ripser.py's float32 filtration) and a diameter threshold
 * (`Infinity`: every simplex with finite diameter).
 */
export class Filtration {
  constructor(input, { threshold = Infinity, round = null, table = null } = {}) {
    const t = table ?? edgeTable(input);
    this.n = t.n;
    this.threshold = threshold;
    if (round) {
      this.len = new Float64Array(t.len.length);
      for (let i = 0; i < t.len.length; i++) this.len[i] = Number.isFinite(t.len[i]) ? round(t.len[i]) : t.len[i];
    } else {
      this.len = t.len;
    }
  }

  edge(i, j) {
    return this.len[i * this.n + j];
  }

  /** Longest edge (0 for a vertex, Infinity if an edge is absent). */
  diam(verts) {
    let m = 0;
    for (let a = 1; a < verts.length; a++) {
      const row = verts[a] * this.n;
      for (let b = 0; b < a; b++) {
        const x = this.len[row + verts[b]];
        if (!(x <= m)) m = x;
      }
    }
    return m;
  }

  /** In the complex: finite diameter <= threshold. */
  present(verts) {
    const d = this.diam(verts);
    return Number.isFinite(d) && d <= this.threshold;
  }

  /**
   * Every simplex with `size` vertices and diameter in [lo, hi] (and present),
   * as { verts, diam }, by clique enumeration on the edges of length <= hi.
   */
  simplices(size, lo, hi) {
    const n = this.n;
    const top = Math.min(hi, this.threshold);
    const out = [];
    if (size === 1) {
      if (lo <= 0 && 0 <= top) for (let v = 0; v < n; v++) out.push({ verts: [v], diam: 0 });
      return out;
    }
    const nbr = [];
    for (let v = 0; v < n; v++) {
      const list = [];
      for (let u = v + 1; u < n; u++) if (this.len[v * n + u] <= top) list.push(u);
      nbr.push(list);
    }
    const verts = [];
    const extend = (cand, diam) => {
      if (verts.length === size) {
        if (diam >= lo) out.push({ verts: verts.slice(), diam });
        return;
      }
      for (const u of cand) {
        let m = diam;
        for (const w of verts) {
          const x = this.len[w * n + u];
          if (x > m) m = x;
        }
        verts.push(u);
        const next = verts.length < size ? cand.filter((y) => y > u && this.len[u * n + y] <= top) : [];
        extend(next, m);
        verts.pop();
      }
    };
    for (let v = 0; v < n; v++) {
      verts.push(v);
      extend(nbr[v], 0);
      verts.pop();
    }
    return out;
  }
}

// ---------------------------------------------------------------------------
// Z/p
// ---------------------------------------------------------------------------

export function mod(x, p) {
  const r = x % p;
  return r < 0 ? r + p : r;
}

export function inverse(a, p) {
  // Fermat: a^(p-2); products stay below 2^53 for p <= 46337.
  let base = mod(a, p);
  let e = p - 2;
  let acc = 1;
  while (e > 0) {
    if (e & 1) acc = (acc * base) % p;
    base = (base * base) % p;
    e = Math.floor(e / 2);
  }
  return acc;
}

/** Determinant of a square matrix over Z/p is non-zero (Gaussian elimination). */
export function invertible(rows, p) {
  const m = rows.map((r) => r.map((x) => mod(x, p)));
  const k = m.length;
  for (let c = 0; c < k; c++) {
    let r = c;
    while (r < k && m[r][c] === 0) r++;
    if (r === k) return false;
    [m[c], m[r]] = [m[r], m[c]];
    const inv = inverse(m[c][c], p);
    for (let i = c + 1; i < k; i++) {
      const f = (m[i][c] * inv) % p;
      if (f === 0) continue;
      for (let j = c; j < k; j++) m[i][j] = mod(m[i][j] - f * m[c][j], p);
    }
  }
  return true;
}

// ---------------------------------------------------------------------------
// Chains
// ---------------------------------------------------------------------------

/** Integer key of an ascending vertex list (one map per simplex size). */
export function keyer(n, size) {
  if (Math.pow(n, size) < Number.MAX_SAFE_INTEGER) {
    return (verts) => {
      let k = 0;
      for (const v of verts) k = k * n + v;
      return k;
    };
  }
  return (verts) => verts.join(',');
}

/** A representative as a Map key -> { verts, c } with c in [1, p). */
export function chainMap(simplices, coefficients, n, p) {
  const size = simplices.length ? simplices[0].length : 1;
  const key = keyer(n, size);
  const out = new Map();
  simplices.forEach((verts, i) => {
    const k = key(verts);
    const prev = out.get(k);
    const c = mod((prev ? prev.c : 0) + coefficients[i], p);
    if (c === 0) out.delete(k);
    else out.set(k, { verts, c });
  });
  return out;
}

/** <f, z>: the sum of products of the coefficients on common simplices, mod p. */
export function pairing(a, b, n, p) {
  if (a.simplices.length === 0 || b.simplices.length === 0) return 0;
  if (a.simplices[0].length !== b.simplices[0].length) return 0;
  const fa = chainMap(a.simplices, a.coefficients, n, p);
  const fb = chainMap(b.simplices, b.coefficients, n, p);
  let s = 0;
  for (const [k, { c }] of fa) {
    const other = fb.get(k);
    if (other) s = (s + c * other.c) % p;
  }
  return s;
}

function wellFormed(F, rep, p, where) {
  const problems = [];
  const k = rep.dimension;
  const { simplices, coefficients } = rep;
  if (!Array.isArray(simplices) || simplices.length === 0) problems.push(`${where}: empty chain`);
  if (coefficients.length !== simplices.length) problems.push(`${where}: ${coefficients.length} coefficients for ${simplices.length} simplices`);
  const seen = new Set();
  for (let i = 0; i < simplices.length; i++) {
    const s = simplices[i];
    if (s.length !== k + 1) {
      problems.push(`${where}: simplex [${s}] has ${s.length} vertices, expected ${k + 1}`);
      continue;
    }
    for (let j = 0; j < s.length; j++) {
      if (!Number.isInteger(s[j]) || s[j] < 0 || s[j] >= F.n) problems.push(`${where}: vertex ${s[j]} out of range`);
      if (j > 0 && !(s[j - 1] < s[j])) problems.push(`${where}: simplex [${s}] is not strictly ascending`);
    }
    const key = s.join(',');
    if (seen.has(key)) problems.push(`${where}: simplex [${s}] listed twice`);
    seen.add(key);
    const c = coefficients[i];
    if (!Number.isInteger(c) || c === 0) problems.push(`${where}: coefficient ${c} of [${s}]`);
    else if (p === 2 ? c !== 1 : !(c > -p / 2 && c <= p / 2)) problems.push(`${where}: coefficient ${c} not normalized to (-p/2, p/2]`);
    if (!F.present(s)) problems.push(`${where}: simplex [${s}] (diameter ${F.diam(s)}) is not in the complex (threshold ${F.threshold})`);
    if (problems.length > 8) break;
  }
  return problems;
}

/** Z1, Z2 and well-formedness of a representative cycle. Returns problems. */
export function checkCycle(F, rep, p) {
  const k = rep.dimension;
  const where = `H${k} cycle [${rep.birth}, ${rep.death})`;
  const problems = wellFormed(F, rep, p, where);
  if (problems.length) return problems;
  if (!(rep.death > rep.birth)) problems.push(`${where}: not a positive-length bar`);
  // Z1
  if (k === 0) {
    let s = 0;
    for (const c of rep.coefficients) s += c;
    if (mod(s, p) !== 0) problems.push(`${where}: coefficients sum to ${s}, not 0 mod ${p}`);
  } else {
    const key = keyer(F.n, k);
    const boundary = new Map();
    rep.simplices.forEach((s, i) => {
      for (let j = 0; j <= k; j++) {
        const face = s.slice(0, j).concat(s.slice(j + 1));
        const fk = key(face);
        boundary.set(fk, mod((boundary.get(fk) ?? 0) + (j % 2 ? -1 : 1) * rep.coefficients[i], p));
      }
    });
    for (const [fk, c] of boundary) {
      if (c !== 0) {
        problems.push(`${where}: boundary is ${c} on face ${fk}`);
        break;
      }
    }
  }
  // Z2
  let top = -Infinity;
  for (const s of rep.simplices) {
    const d = F.diam(s);
    if (d > rep.birth) problems.push(`${where}: simplex [${s}] has diameter ${d} > birth`);
    if (d > top) top = d;
  }
  if (top !== rep.birth) problems.push(`${where}: longest simplex ${top}, birth ${rep.birth}`);
  return problems;
}

/**
 * The coboundary of a cochain, sparse: Map key -> { verts, c, diam } over the
 * (k+1)-simplices with finite diameter (inside or outside the threshold).
 */
export function coboundary(F, rep, p) {
  const k = rep.dimension;
  const n = F.n;
  const key = keyer(n, k + 2);
  const out = new Map();
  rep.simplices.forEach((s, i) => {
    const c = rep.coefficients[i];
    const ds = F.diam(s);
    let below = 0;
    for (let x = 0; x < n; x++) {
      while (below < s.length && s[below] < x) below++;
      if (below < s.length && s[below] === x) continue;
      let diam = ds;
      let ok = true;
      for (const v of s) {
        const e = F.len[v * n + x];
        if (!Number.isFinite(e)) {
          ok = false;
          break;
        }
        if (e > diam) diam = e;
      }
      if (!ok) continue;
      const t = s.slice(0, below).concat([x], s.slice(below));
      const tk = key(t);
      const prev = out.get(tk);
      const v = mod((prev ? prev.c : 0) + (below % 2 ? -c : c), p);
      if (prev) prev.c = v;
      else out.set(tk, { verts: t, c: v, diam });
    }
  });
  for (const [tk, e] of out) if (e.c === 0) out.delete(tk);
  return out;
}

/** C1, C2, C3 and well-formedness of a representative cocycle. Returns problems. */
export function checkCocycle(F, rep, p) {
  const k = rep.dimension;
  const essential = rep.death === Infinity;
  const where = `H${k} cocycle [${rep.birth}, ${rep.death})`;
  const problems = wellFormed(F, rep, p, where);
  if (problems.length) return problems;
  if (!(rep.death > rep.birth)) problems.push(`${where}: not a positive-length bar`);
  // C2
  let lo = Infinity;
  for (const s of rep.simplices) {
    const d = F.diam(s);
    if (d < rep.birth) problems.push(`${where}: simplex [${s}] has diameter ${d} < birth`);
    if (!essential && d > rep.death) problems.push(`${where}: simplex [${s}] has diameter ${d} > death`);
    if (d < lo) lo = d;
  }
  if (lo !== rep.birth) problems.push(`${where}: shortest simplex ${lo}, birth ${rep.birth}`);
  // C1, C3
  let first = Infinity;
  for (const e of coboundary(F, rep, p).values()) {
    if (essential) {
      if (e.diam <= F.threshold) {
        problems.push(`${where}: coboundary ${e.c} on [${e.verts}] (diameter ${e.diam}) inside the complex`);
        break;
      }
    } else if (e.diam < rep.death) {
      problems.push(`${where}: coboundary ${e.c} on [${e.verts}] (diameter ${e.diam}) below the death`);
      break;
    }
    if (e.diam < first) first = e.diam;
  }
  if (!essential && first !== rep.death) problems.push(`${where}: earliest non-zero coboundary at ${first}, death ${rep.death}`);
  return problems;
}

// ---------------------------------------------------------------------------
// Linear algebra over Z/p: sparse vectors as arrays of [row, c], rows
// strictly decreasing, c in [1, p); pivot = largest row.
// ---------------------------------------------------------------------------

function axpy(x, y, a, p) {
  // x + a * y
  const out = [];
  let i = 0;
  let j = 0;
  while (i < x.length || j < y.length) {
    if (j >= y.length || (i < x.length && x[i][0] > y[j][0])) {
      out.push(x[i++]);
    } else if (i >= x.length || y[j][0] > x[i][0]) {
      const c = (a * y[j][1]) % p;
      if (c) out.push([y[j][0], c]);
      j++;
    } else {
      const c = (x[i][1] + a * y[j][1]) % p;
      if (c) out.push([x[i][0], c]);
      i++;
      j++;
    }
  }
  return out;
}

export class Eliminator {
  constructor(p) {
    this.p = p;
    this.pivots = new Map();
  }

  /** The vector minus a combination of the stored ones: [] iff it is in their span. */
  reduce(vec) {
    let v = vec;
    while (v.length) {
      const piv = this.pivots.get(v[0][0]);
      if (!piv) return v;
      v = axpy(v, piv, this.p - v[0][1], this.p);
    }
    return v;
  }

  /** Adds a vector; false if it was already in the span. */
  insert(vec) {
    const r = this.reduce(vec);
    if (!r.length) return false;
    const inv = inverse(r[0][1], this.p);
    this.pivots.set(r[0][0], r.map(([row, c]) => [row, (c * inv) % this.p]));
    return true;
  }
}

function toVector(map, rowOf, p) {
  const out = [];
  for (const [k, c] of map) {
    const c2 = mod(c, p);
    if (!c2) continue;
    const row = rowOf.get(k);
    if (row === undefined) continue;
    out.push([row, c2]);
  }
  out.sort((a, b) => b[0] - a[0]);
  return out;
}

/**
 * Z3 and Z4 for the cycles of one bar value (dimension k >= 1, all with the
 * same birth b and death d), by elimination over Z/p. Projecting away the
 * simplices of diameter < b turns "modulo Z(K_<b)" into a plain span:
 * z is in Z(K_<b) + B(K_t) iff its part at diameters >= b is a combination of
 * the same parts of boundaries of (k+1)-simplices of K_t. The cycles must be
 * independent modulo the boundaries of K_<d (Z3, with multiplicity) and in
 * the span of the boundaries of K_d (Z4). `limit` bounds the number of
 * (k+1)-simplices; above it the check is skipped (returns null).
 */
export function cycleBarsLinearAlgebra(F, cycles, p, limit = Infinity) {
  const { dimension: k, birth: b, death: d } = cycles[0];
  const n = F.n;
  const keyK = keyer(n, k + 1);
  const rowsList = F.simplices(k + 1, b, d);
  rowsList.sort((x, y) => x.diam - y.diam || (keyK(x.verts) < keyK(y.verts) ? -1 : 1));
  const rowOf = new Map();
  rowsList.forEach((s, i) => rowOf.set(keyK(s.verts), i));
  const gens = F.simplices(k + 2, b, d);
  if (gens.length > limit) return null;
  gens.sort((x, y) => x.diam - y.diam);
  const genVector = (t) => {
    const m = new Map();
    for (let j = 0; j <= k + 1; j++) {
      const face = t.verts.slice(0, j).concat(t.verts.slice(j + 1));
      m.set(keyK(face), j % 2 ? -1 : 1);
    }
    return toVector(m, rowOf, p);
  };
  const zVector = (z) => {
    const m = new Map();
    z.simplices.forEach((s, i) => m.set(keyK(s), z.coefficients[i]));
    return toVector(m, rowOf, p);
  };
  const problems = [];
  const below = new Eliminator(p);
  let g = 0;
  for (; g < gens.length && gens[g].diam < d; g++) below.insert(genVector(gens[g]));
  for (const z of cycles) {
    if (!below.insert(zVector(z))) {
      problems.push(`H${k} cycle [${b}, ${d}): in Z(K_<b) + B(K_<d) + (the other cycles of this bar value): not born at b, or dead before d`);
    }
  }
  const upTo = new Eliminator(p);
  for (const t of gens) upTo.insert(genVector(t));
  for (const z of cycles) {
    if (upTo.reduce(zVector(z)).length) problems.push(`H${k} cycle [${b}, ${d}): not in Z(K_<b) + B(K_d): does not die at d`);
  }
  return { problems, generators: gens.length };
}

/**
 * Z3 and Z4 for 0-cycles of every finite H0 bar, by one union-find sweep over
 * the edges: at each death value d, every cycle must be non-zero on the
 * components of K_<d (some component's coefficients do not sum to 0) and
 * zero on those of K_d. Multiplicity: the cycles of one death value must be
 * independent on the components of K_<d.
 */
export function cycleH0(F, cycles, p) {
  const n = F.n;
  const edges = [];
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      const x = F.len[i * n + j];
      if (Number.isFinite(x) && x <= F.threshold) edges.push([x, i, j]);
    }
  }
  edges.sort((a, b) => a[0] - b[0]);
  const parent = Int32Array.from({ length: n }, (_, i) => i);
  const find = (x) => {
    while (parent[x] !== x) {
      parent[x] = parent[parent[x]];
      x = parent[x];
    }
    return x;
  };
  const byDeath = new Map();
  for (const z of cycles) {
    if (!byDeath.has(z.death)) byDeath.set(z.death, []);
    byDeath.get(z.death).push(z);
  }
  const deaths = [...byDeath.keys()].sort((a, b) => a - b);
  const sums = (z) => {
    const m = new Map();
    z.simplices.forEach(([v], i) => {
      const r = find(v);
      m.set(r, mod((m.get(r) ?? 0) + z.coefficients[i], p));
    });
    for (const [r, c] of m) if (c === 0) m.delete(r);
    return m;
  };
  const problems = [];
  let e = 0;
  for (const d of deaths) {
    while (e < edges.length && edges[e][0] < d) {
      parent[find(edges[e][1])] = find(edges[e][2]);
      e++;
    }
    const group = byDeath.get(d);
    // Independence on the components of K_<d: the vectors of component sums.
    const el = new Eliminator(p);
    for (const z of group) {
      const m = sums(z);
      if (m.size === 0) problems.push(`H0 cycle [0, ${d}): already a boundary before its death`);
      else if (!el.insert(toVector(m, new Map([...m.keys()].map((r) => [r, r])), p))) {
        problems.push(`H0 cycles dying at ${d}: not independent before the death`);
      }
    }
    while (e < edges.length && edges[e][0] <= d) {
      parent[find(edges[e][1])] = find(edges[e][2]);
      e++;
    }
    for (const z of group) if (sums(z).size) problems.push(`H0 cycle [0, ${d}): not a boundary at its death`);
  }
  return problems;
}

/**
 * Whether a k-cochain restricted to K_t is a coboundary there. k = 0: only
 * the zero cochain; k = 1: potentials on the graph of K_t; k >= 2:
 * elimination with the coboundaries of the (k-1)-simplices of K_t.
 */
export function isCoboundaryOn(F, rep, t, p) {
  const k = rep.dimension;
  const n = F.n;
  const keyK = keyer(n, k + 1);
  const values = new Map();
  rep.simplices.forEach((s, i) => {
    if (F.diam(s) <= t) values.set(keyK(s), { verts: s, c: mod(rep.coefficients[i], p) });
  });
  for (const [kk, v] of values) if (v.c === 0) values.delete(kk);
  if (k === 0) return values.size === 0;
  if (k === 1) {
    const value = (a, b) => {
      // f on the edge [min, max], with the orientation sign for (a -> b)
      const lo = Math.min(a, b);
      const hi = Math.max(a, b);
      const v = values.get(keyK([lo, hi]));
      const c = v ? v.c : 0;
      return a < b ? c : mod(-c, p);
    };
    const pot = new Float64Array(n).fill(NaN);
    for (let s = 0; s < n; s++) {
      if (!Number.isNaN(pot[s])) continue;
      pot[s] = 0;
      const stack = [s];
      while (stack.length) {
        const a = stack.pop();
        for (let b = 0; b < n; b++) {
          if (b === a) continue;
          const x = F.len[a * n + b];
          if (!(x <= t) || x > F.threshold) continue;
          const want = mod(pot[a] + value(a, b), p);
          if (Number.isNaN(pot[b])) {
            pot[b] = want;
            stack.push(b);
          } else if (pot[b] !== want) {
            return false;
          }
        }
      }
    }
    return true;
  }
  const rows = F.simplices(k + 1, 0, t);
  const rowOf = new Map();
  rows.forEach((s, i) => rowOf.set(keyK(s.verts), i));
  const keyF = keyer(n, k);
  const cof = new Map();
  for (const s of rows) {
    for (let j = 0; j <= k; j++) {
      const face = s.verts.slice(0, j).concat(s.verts.slice(j + 1));
      const fk = keyF(face);
      if (!cof.has(fk)) cof.set(fk, new Map());
      cof.get(fk).set(keyK(s.verts), j % 2 ? -1 : 1);
    }
  }
  const el = new Eliminator(p);
  for (const m of cof.values()) el.insert(toVector(m, rowOf, p));
  const target = new Map();
  for (const [kk, v] of values) target.set(kk, v.c);
  return el.reduce(toVector(target, rowOf, p)).length === 0;
}

/** f - g, as a representative (same dimension). */
export function difference(f, g, n, p) {
  const fm = chainMap(f.simplices, f.coefficients, n, p);
  const gm = chainMap(g.simplices, g.coefficients, n, p);
  for (const [k, { verts, c }] of gm) {
    const prev = fm.get(k);
    const v = mod((prev ? prev.c : 0) - c, p);
    if (v === 0) fm.delete(k);
    else fm.set(k, { verts, c: v });
  }
  const simplices = [];
  const coefficients = [];
  for (const { verts, c } of fm.values()) {
    simplices.push(verts);
    coefficients.push(c);
  }
  return { dimension: f.dimension, birth: f.birth, death: f.death, simplices, coefficients };
}
