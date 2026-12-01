/**
 * Integration test of the ellipsoidal Čech figure (EllipsoidCechExample.tsx): its own computation
 * (computeEllipsoidCech) through @topolab/tda, its triangles checked against an independent minimal common radius
 * of the ellipses (enclosed by a dual lower bound and a primal upper bound), and the
 * numbers its caption states.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import * as tda from "@topolab/tda";
import {
  DEFAULT_AXES,
  DEFAULT_MIN_PERSISTENCE,
  DEFAULT_RADIUS,
  computeEllipsoidCech,
  type Ellipse,
} from "../../src/tda-docs/examples/ellipsoid-cech-example.ts";
import { longest } from "../../src/tda-docs/examples/live-figure.ts";

await tda.load();

/** The quadratic form of ellipse `e`: `q(x) = (x − c)ᵀ A (x − c)` is the squared radius at which x lies on it. */
function form(e: Ellipse): { a: number; b: number; d: number; c: [number, number] } {
  const [co, si] = [Math.cos(e.angle), Math.sin(e.angle)];
  const [l0, l1] = [1 / e.semiAxes[0] ** 2, 1 / e.semiAxes[1] ** 2];
  return {
    a: l0 * co * co + l1 * si * si,
    b: (l0 - l1) * co * si,
    d: l0 * si * si + l1 * co * co,
    c: e.center,
  };
}

const q = (f: ReturnType<typeof form>, x: number, y: number) => {
  const [dx, dy] = [x - f.c[0], y - f.c[1]];
  return f.a * dx * dx + 2 * f.b * dx * dy + f.d * dy * dy;
};

/** For weights w: the minimiser of Σ wᵢ qᵢ (closed form) and the minimum, a lower bound of min max qᵢ (weak duality). */
function weighted(fs: ReturnType<typeof form>[], w: number[]): { x: number; y: number; low: number } {
  let [a, b, d, u, v] = [0, 0, 0, 0, 0];
  fs.forEach((f, i) => {
    a += w[i]! * f.a;
    b += w[i]! * f.b;
    d += w[i]! * f.d;
    u += w[i]! * (f.a * f.c[0] + f.b * f.c[1]);
    v += w[i]! * (f.b * f.c[0] + f.d * f.c[1]);
  });
  const det = a * d - b * b;
  const x = (d * u - b * v) / det;
  const y = (a * v - b * u) / det;
  return { x, y, low: fs.reduce((s, f, i) => s + w[i]! * q(f, x, y), 0) };
}

/**
 * The smallest radius at which the ellipses share a point, enclosed: the dual (concave in the weights) maximised over
 * the simplex by grid refinement gives a lower bound, and the largest gauge at its minimiser an upper bound.
 */
function commonRadius(es: Ellipse[]): { low: number; high: number } {
  const fs = es.map(form);
  const n = fs.length;
  let centre = Array.from({ length: n - 1 }, () => 1 / n);
  let half = 0.5;
  let best = { w: [...centre, 1 / n], low: -Infinity };
  for (let round = 0; round < 80; round++) {
    const steps = 16;
    const grid: number[][] = [];
    if (n === 2) for (let i = -steps; i <= steps; i++) grid.push([centre[0]! + (i / steps) * half]);
    else
      for (let i = -steps; i <= steps; i++)
        for (let j = -steps; j <= steps; j++)
          grid.push([centre[0]! + (i / steps) * half, centre[1]! + (j / steps) * half]);
    for (const g of grid) {
      const last = 1 - g.reduce((s, x) => s + x, 0);
      const w = [...g, last];
      if (w.some((x) => x < 0)) continue;
      const r = weighted(fs, w);
      if (r.low > best.low) best = { w, low: r.low };
    }
    centre = best.w.slice(0, n - 1);
    half *= 0.7;
  }
  const { x, y, low } = weighted(fs, best.w);
  const high = Math.max(...fs.map((f) => q(f, x, y)));
  return { low: Math.sqrt(Math.max(low, 0)), high: Math.sqrt(high) };
}

const key = (vs: number[]) => vs.join("-");

// The pair and triple radii are numerical: the reference comparison of Numerical contracts allows 6e-6 relative on
// squared radii, 3e-6 on radii, and the pair radii differ from the enclosure by up to 2e-7 here.
test("the nerve's edges and triangles enter at the ellipses' common radius; the marked triangles have none at r", () => {
  for (const [r, axes] of [
    [1.9, 2],
    [2.1, 2],
    [1.2, 1],
    [2.4, 3],
  ] as const) {
    const res = computeEllipsoidCech(tda, r, axes, 0);
    for (const c of [...(res.nerve[1] ?? []), ...(res.nerve[2] ?? [])]) {
      const { low, high } = commonRadius(c.vertices.map((v) => res.ellipses[v]!));
      assert.ok(high - low <= 1e-7 * high, `no enclosure for ${key(c.vertices)}: [${low}, ${high}]`);
      assert.ok(
        c.value >= low * (1 - 3e-6) && c.value <= high * (1 + 3e-6),
        `nerve ${key(c.vertices)}: ${c.value} outside [${low}, ${high}]`,
      );
      assert.ok(c.value <= r);
    }
    for (const c of res.flagOnly) {
      const { low } = commonRadius(c.vertices.map((v) => res.ellipses[v]!));
      assert.ok(low > r, `marked ${key(c.vertices)} has a common point at ${low} <= ${r}`);
      // Its edges are in the nerve: the three ellipses meet in pairs.
      const edges = new Set((res.nerve[1] ?? []).map((e) => key(e.vertices)));
      const [a, b, d] = c.vertices as [number, number, number];
      for (const e of [
        [a, b],
        [a, d],
        [b, d],
      ])
        assert.ok(edges.has(key(e)));
    }
  }
});

test("both complexes have the same edges; the nerve's triangles are the flag complex's minus the marked ones", () => {
  for (let i = 30; i <= 240; i += 15) {
    const r = i / 100;
    for (const axes of [1, 2, 3]) {
      const res = computeEllipsoidCech(tda, r, axes, 0);
      assert.deepEqual(
        (res.nerve[1] ?? []).map((e) => key(e.vertices)).sort(),
        (res.flag[1] ?? []).map((e) => key(e.vertices)).sort(),
        `edges r=${r} axes=${axes}`,
      );
      assert.equal((res.nerve[2] ?? []).length + res.flagOnly.length, (res.flag[2] ?? []).length);
      for (const e of res.nerve[1] ?? []) {
        const f = res.flag[1]!.find((x) => key(x.vertices) === key(e.vertices))!;
        assert.equal(f.value, 2 * e.value);
      }
    }
  }
});

test("the default view: one marked triangle, 1-4-9, which fills the loop of the flag complex", () => {
  const res = computeEllipsoidCech(tda, DEFAULT_RADIUS, DEFAULT_AXES, DEFAULT_MIN_PERSISTENCE);
  assert.deepEqual(
    res.flagOnly.map((c) => key(c.vertices)),
    ["1-4-9"],
  );
  assert.deepEqual(res.loops, { nerve: 1, flag: 0 });
  assert.equal(res.nerve[1]!.length, 43);
  assert.equal(res.nerve[2]!.length, 59);
  assert.equal(res.flag[2]!.length, 60);
});

test("caption: at axes 2 the flag complex fills the loop from r = 1.84, the nerve at 2.11", () => {
  assert.equal(computeEllipsoidCech(tda, 1.83, 2, 0).loops.flag, 1);
  assert.equal(computeEllipsoidCech(tda, 1.84, 2, 0).loops.flag, 0);
  assert.equal(computeEllipsoidCech(tda, 2.11, 2, 0).loops.nerve, 1);
  assert.equal(computeEllipsoidCech(tda, 2.12, 2, 0).loops.nerve, 0);
  const h1 = longest(computeEllipsoidCech(tda, 2, 2, 0).pairs, 1);
  assert.equal(h1[0]!.birth.toFixed(3), "0.679");
  assert.equal(h1[0]!.death.toFixed(3), "2.112");
});

test("caption: 50 H1 pairs at minPersistence 0, 49 of them shorter than 0.01, and only the loop at 0.01", () => {
  const all = longest(computeEllipsoidCech(tda, 2, 2, 0).pairs, 1);
  assert.equal(all.length, 50);
  assert.equal(all.filter((p) => p.death - p.birth < 0.01).length, 49);
  const kept = longest(computeEllipsoidCech(tda, 2, 2, 0.01).pairs, 1);
  assert.equal(kept.length, 1);
  assert.equal(kept[0]!.death, all[0]!.death);
});
