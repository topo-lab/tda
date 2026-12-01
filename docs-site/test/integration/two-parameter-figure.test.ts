/**
 * Integration test of the two-parameter persistence figure: builds its inputs with two-parameter-example.ts,
 * runs the vendored `@topolab/tda` as TwoParameterExample.tsx does, and checks what the figure displays
 * against computations that do not use the two-parameter engine:
 *
 *  - the Hilbert function at every grid point against the Betti numbers of the Rips complex of the points
 *    with value at most a, at scale r (`ripsPersistence`, `bettiNumbers`);
 *  - the barcode along a line against the persistence (`persistence`) of the bifiltration built here,
 *    simplex by simplex, with every grade (rounded up to the coarsening grid, when there is one) pushed
 *    onto the line;
 *  - the barcodes of the augmented arrangement against those of a reduction per line;
 *  - the module of each RIVET preset against the same module built here from its points, its cells or by
 *    hand.
 *
 * The values figures-two-parameter.cy.ts asserts in the browser are pinned here.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  bettiNumbers,
  bifiltrationPresentation,
  bigradedBetti,
  coarsenPresentation,
  fiberedBarcode,
  functionRipsPresentation,
  load,
  persistence,
  pointCloud,
  ripsPersistence,
  rivetPresentation,
} from "@topolab/tda";
import type { FiberedBarcode } from "@topolab/tda";
import { augmentedArrangement } from "@topolab/tda/experimental";
import {
  DEFAULT_BINS,
  DEFAULT_DEGREE,
  DEFAULT_K,
  DEFAULT_LINE,
  DEFAULT_N,
  POINT_SETS,
  RIVET_PRESETS,
  barsOf,
  cloudView,
  codensityRank,
  complexAt,
  dimensionAt,
  fmt,
  lineLiteral,
  makePoints,
  pointAt,
  type Line,
  type PointSetKind,
} from "../../src/tda-docs/examples/two-parameter-example.ts";

await load();

type Presentation = ReturnType<typeof functionRipsPresentation>;

/** The module as the figure computes it. */
function moduleOf(kind: PointSetKind, n: number, k: number, degree: number, bins: number) {
  const coords = makePoints(kind, n);
  const values = codensityRank(coords, k);
  const full = functionRipsPresentation({ coords, d: 2 }, values, { degree });
  const presentation = bins ? coarsenPresentation(full, { xbins: bins, ybins: bins }) : full;
  return { coords, values, full, presentation, betti: bigradedBetti(presentation) };
}

/**
 * RIVET's grid, as coarsenPresentation documents it: lo + (hi − lo)·k / bins, k = 1 … bins, the last at hi;
 * null (the axis left as it is) when the axis has at most `bins` distinct grades.
 */
function grid(axis: ArrayLike<number>, bins: number): number[] | null {
  if (axis.length <= bins) return null;
  const lo = axis[0]!;
  const hi = axis[axis.length - 1]!;
  const g = Array.from({ length: bins }, (_, k) => lo + ((hi - lo) * (k + 1)) / bins);
  g[bins - 1] = hi;
  return g.filter((v, i) => i === 0 || v !== g[i - 1]);
}

/** The least grid value at least v, or Infinity (no grid: v). */
function roundUp(g: number[] | null, v: number): number {
  if (!g) return v;
  for (const x of g) if (x >= v) return x;
  return Infinity;
}

/** The push of a grade onto the line `point + t · direction`: the least t at which the line is above it. */
function push(g: [number, number], point: readonly number[], direction: readonly number[]): number {
  const along = (v: number, p: number, d: number) => (d > 0 ? (v - p) / d : v <= p ? -Infinity : Infinity);
  return Math.max(along(g[0], point[0]!, direction[0]!), along(g[1], point[1]!, direction[1]!));
}

/**
 * The barcode along a line computed without the two-parameter engine: every simplex of the function-Rips
 * bifiltration up to triangles, its grade (largest value, longest edge) rounded up to the grid, pushed
 * onto the line, and the one-parameter filtration reduced by `persistence`.
 */
function pushedBarcode(
  coords: Float64Array,
  values: Float64Array,
  degree: number,
  grids: { x: number[] | null; y: number[] | null } | null,
  point: readonly number[],
  direction: readonly number[],
): [number, number][] {
  const n = values.length;
  const dist = (i: number, j: number) =>
    Math.sqrt((coords[2 * i]! - coords[2 * j]!) ** 2 + (coords[2 * i + 1]! - coords[2 * j + 1]!) ** 2);
  const vertices: number[] = [];
  const offsets: number[] = [0];
  const filtrations: number[] = [];
  const add = (simplex: number[], x: number, y: number) => {
    const t = push([roundUp(grids?.x ?? null, x), roundUp(grids?.y ?? null, y)], point, direction);
    if (!Number.isFinite(t)) return;
    vertices.push(...simplex);
    offsets.push(vertices.length);
    filtrations.push(t);
  };
  for (let i = 0; i < n; i++) add([i], values[i]!, 0);
  for (let i = 0; i < n; i++)
    for (let j = i + 1; j < n; j++) add([i, j], Math.max(values[i]!, values[j]!), dist(i, j));
  if (degree >= 1) {
    for (let i = 0; i < n; i++)
      for (let j = i + 1; j < n; j++)
        for (let k = j + 1; k < n; k++)
          add(
            [i, j, k],
            Math.max(values[i]!, values[j]!, values[k]!),
            Math.max(dist(i, j), dist(i, k), dist(j, k)),
          );
  }
  const D = persistence({ vertices, offsets, filtrations });
  return barsOf(D.pairs[degree] ?? [])
    .filter((b) => b.death === Infinity || b.death - b.birth > 1e-9)
    .map((b) => [b.birth, b.death] as [number, number])
    .sort((p, q) => p[0] - q[0] || p[1] - q[1]);
}

function sameBars(actual: [number, number][], expected: [number, number][], what: string) {
  assert.equal(
    actual.length,
    expected.length,
    `${what}: ${JSON.stringify(actual)} vs ${JSON.stringify(expected)}`,
  );
  actual.forEach(([b, d], i) => {
    const [eb, ed] = expected[i]!;
    assert.ok(Math.abs(b - eb) < 1e-9, `${what} bar ${i}: birth ${b} vs ${eb}`);
    assert.ok(d === ed || Math.abs(d - ed) < 1e-9, `${what} bar ${i}: death ${d} vs ${ed}`);
  });
}

function fiberedBars(p: Presentation, line: Line) {
  const b = fiberedBarcode(p, line);
  return {
    bars: barsOf(b.pairs)
      .filter((x) => x.death === Infinity || x.death - x.birth > 1e-9)
      .map((x) => [x.birth, x.death] as [number, number])
      .sort((p, q) => p[0] - q[0] || p[1] - q[1]),
    point: b.point,
    direction: b.direction,
  };
}

test("the figure's defaults: the circle, 200 points, k = 8, H1, 40 bins, from the augmented arrangement", () => {
  assert.equal(DEFAULT_N, 200);
  assert.equal(DEFAULT_K, 8);
  assert.equal(DEFAULT_DEGREE, 1);
  assert.equal(DEFAULT_BINS, 40);
  assert.equal(lineLiteral(DEFAULT_LINE), "{ point: [0.6, 1], angle: 70 }");
});

test("the default module: presentation, arrangement, the bar along the default line, the complex at the square handle", () => {
  const m = moduleOf("circle", DEFAULT_N, DEFAULT_K, 1, DEFAULT_BINS);
  const b = m.betti;
  assert.deepEqual([b.b0.length / 2, b.b1.length / 2, b.b2.length / 2], [20, 27, 7]);
  assert.deepEqual([b.xs.length, b.ys.length], [21, 26]);
  assert.deepEqual(cloudView(m.presentation.ys), { x0: 0, x1: 1, y0: 0, y1: 2 });
  assert.equal(Math.max(...b.hilbert), 2);

  const arrangement = augmentedArrangement(m.presentation);
  assert.deepEqual(
    [arrangement.anchors.length / 2, arrangement.cells, arrangement.templates],
    [203, 6798, 72],
  );
  const fromCells = arrangement.fiberedBarcode(DEFAULT_LINE);
  const reduced = fiberedBarcode(m.presentation, DEFAULT_LINE);
  assert.deepEqual(Array.from(fromCells.pairs), Array.from(reduced.pairs));
  const bars = barsOf(fromCells.pairs);
  assert.equal(bars.length, 1);
  const [bar] = bars;
  assert.equal(`[${fmt(bar!.birth)}, ${fmt(bar!.death)})`, "[-0.239, 0.634)");
  const at = (t: number) =>
    pointAt(fromCells.point, fromCells.direction, t)
      .map((v) => fmt(v))
      .join(", ");
  assert.equal(at(bar!.birth), "0.518, 0.776");
  assert.equal(at(bar!.death), "0.817, 1.596");

  // The bars that contain t = 0 are the classes at the square handle: as many as the Hilbert function says.
  const dim = dimensionAt(b.xs, b.ys, b.hilbert, DEFAULT_LINE.point[0], DEFAULT_LINE.point[1]);
  assert.equal(dim, 1);
  assert.equal(bars.filter((x) => x.birth <= 0 && 0 < x.death).length, dim);
  const k = complexAt(m.coords, m.values, DEFAULT_LINE.point[0], DEFAULT_LINE.point[1]);
  assert.deepEqual([k.points, k.edgeCount], [120, 2401]);
  arrangement.dispose();
});

test("the arrangement and a reduction per line give the same bars, bit for bit, on every line the figure can show", () => {
  for (const kind of POINT_SETS.map((s) => s.id)) {
    for (const degree of [0, 1]) {
      for (const bins of [10, 20, 40]) {
        const m = moduleOf(kind, DEFAULT_N, DEFAULT_K, degree, bins);
        const view = cloudView(m.presentation.ys);
        const arrangement = augmentedArrangement(m.presentation);
        const lines: Line[] = [];
        for (let i = 0; i <= 10; i++)
          for (let j = 0; j <= 4; j++)
            lines.push({
              point: [i / 10, Math.round((j / 4) * view.y1 * 1000) / 1000],
              angle: (17 * i + 23 * j) % 91,
            });
        const a = arrangement.fiberedBarcode(lines);
        const r = fiberedBarcode(m.presentation, lines);
        a.forEach((x, i) => {
          assert.deepEqual(
            Array.from(x.pairs),
            Array.from(r[i]!.pairs),
            `${kind} H${degree} ${bins} bins ${lineLiteral(lines[i]!)}`,
          );
        });
        arrangement.dispose();
      }
    }
  }
});

test("the Hilbert function is the Betti number of the Rips complex of the points with value at most a, at r", () => {
  const cases: [PointSetKind, number, number][] = [
    ...POINT_SETS.flatMap((s) => [
      [s.id, 0, DEFAULT_BINS] as [PointSetKind, number, number],
      [s.id, 1, DEFAULT_BINS] as [PointSetKind, number, number],
    ]),
    ["circle", 1, 0],
    ["circle", 1, 10],
  ];
  for (const [kind, degree, bins] of cases) {
    const m = moduleOf(kind, DEFAULT_N, DEFAULT_K, degree, bins);
    const { xs, ys, hilbert } = m.betti;
    for (let ix = 0; ix < xs.length; ix++) {
      const rows: number[][] = [];
      for (let i = 0; i < m.values.length; i++)
        if (m.values[i]! <= xs[ix]!) rows.push([m.coords[2 * i]!, m.coords[2 * i + 1]!]);
      const D = rows.length ? ripsPersistence(pointCloud(rows), { maxDim: degree }) : null;
      for (let iy = 0; iy < ys.length; iy++) {
        // Just above the grid value: an edge of exactly that length is in, whichever engine measured it.
        const r = ys[iy]! * (1 + 1e-12);
        const want = D ? (bettiNumbers(D, r)[degree] ?? 0) : 0;
        assert.equal(
          hilbert[iy * xs.length + ix],
          want,
          `${kind} H${degree} ${bins} bins at (${xs[ix]}, ${ys[iy]})`,
        );
      }
    }
  }
});

test("the barcode along a line is the persistence of the bifiltration pushed onto the line", () => {
  const lines: Line[] = [
    DEFAULT_LINE,
    { point: [0, 0], angle: 45 },
    { point: [0.5, 0], angle: 90 },
    { point: [0, 0.8], angle: 0 },
    { point: [0.3, 0.2], angle: 30 },
    { point: [0.9, 1.4], angle: 80 },
  ];
  for (const kind of ["circle", "eight"] as const) {
    for (const degree of [0, 1]) {
      for (const bins of [0, 10]) {
        const m = moduleOf(kind, 50, DEFAULT_K, degree, bins);
        const grids = bins ? { x: grid(m.full.xs, bins), y: grid(m.full.ys, bins) } : null;
        for (const line of lines) {
          const f = fiberedBars(m.presentation, line);
          const e = pushedBarcode(m.coords, m.values, degree, grids, f.point, f.direction);
          sameBars(f.bars, e, `${kind} H${degree} ${bins} bins ${lineLiteral(line)}`);
        }
      }
    }
  }
});

test("a known input: 50 points, no bins, a reduction per line, along the default line", () => {
  const m = moduleOf("circle", 50, DEFAULT_K, 1, 0);
  const b = m.betti;
  assert.deepEqual([b.b0.length / 2, b.b1.length / 2, b.b2.length / 2], [9, 10, 1]);
  assert.deepEqual([b.xs.length, b.ys.length], [10, 12]);
  const raw = fiberedBarcode(m.presentation, DEFAULT_LINE);
  const bars = barsOf(raw.pairs);
  assert.deepEqual(
    bars.map((x) => `[${fmt(x.birth)}, ${fmt(x.death)})`),
    ["[0.468, 0.697)"],
  );
  const at = (t: number) =>
    pointAt(raw.point, raw.direction, t)
      .map((v) => fmt(v))
      .join(", ");
  assert.equal(at(bars[0]!.birth), "0.760, 1.440");
  assert.equal(at(bars[0]!.death), "0.839, 1.655");
  // Independently: the same bar from the pushed bifiltration.
  sameBars(
    bars.map((x) => [x.birth, x.death]),
    pushedBarcode(m.coords, m.values, 1, null, raw.point, raw.direction),
    "known input",
  );
  assert.equal(dimensionAt(b.xs, b.ys, b.hilbert, 0.6, 1), 0);
  const k = complexAt(m.coords, m.values, 0.6, 1);
  assert.deepEqual([k.points, k.edgeCount], [30, 195]);
});

test("H0 at the defaults: the presentation, the arrangement and the bars along the default line", () => {
  const m = moduleOf("circle", DEFAULT_N, DEFAULT_K, 0, DEFAULT_BINS);
  const b = m.betti;
  assert.deepEqual([b.b0.length / 2, b.b1.length / 2, b.b2.length / 2], [130, 187, 58]);
  assert.deepEqual(cloudView(m.presentation.ys), { x0: 0, x1: 1, y0: 0, y1: 3 });
  const arrangement = augmentedArrangement(m.presentation);
  assert.deepEqual(
    [arrangement.anchors.length / 2, arrangement.cells, arrangement.templates],
    [686, 103660, 622],
  );
  const bars = barsOf(arrangement.fiberedBarcode(DEFAULT_LINE).pairs);
  assert.equal(bars.length, 25);
  assert.equal(bars.filter((x) => x.death === Infinity).length, 1);
  assert.equal(
    bars.filter((x) => x.birth <= 0 && 0 < x.death).length,
    dimensionAt(b.xs, b.ys, b.hilbert, 0.6, 1),
  );
  arrangement.dispose();
});

test("the RIVET presets: the module each file describes, built here without the file", () => {
  const preset = (id: string) => RIVET_PRESETS.find((p) => p.id === id)!;
  const grades = (betti: ReturnType<typeof bigradedBetti>) =>
    [betti.b0, betti.b1, betti.b2].map((g) => Array.from(g));
  const close = (a: number[][], b: number[][], what: string) => {
    assert.deepEqual(
      a.map((g) => g.length),
      b.map((g) => g.length),
      what,
    );
    a.forEach((g, i) =>
      g.forEach((v, j) => assert.ok(Math.abs(v - b[i]![j]!) <= 1e-15, `${what}: ${v} vs ${b[i]![j]}`)),
    );
  };

  // Points, ball density: RIVET's balldensity[] with an empty bracket, computed here, by decreasing value.
  const points = preset("points");
  const rows = points.text
    .split("\n")
    .filter((l) => /^-?[\d.]+,-?[\d.]+$/.test(l))
    .map((l) => l.split(",").map(Number));
  assert.equal(rows.length, 10);
  const dist = (i: number, j: number) =>
    Math.sqrt((rows[i]![0]! - rows[j]![0]!) ** 2 + (rows[i]![1]! - rows[j]![1]!) ** 2);
  const all: number[] = [];
  for (let i = 0; i < rows.length; i++) for (let j = i + 1; j < rows.length; j++) all.push(dist(i, j));
  all.sort((a, b) => a - b);
  const radius = all[Math.floor(all.length / 5) - 1]!;
  const counts = rows.map((_, i) => rows.filter((__, j) => dist(i, j) <= radius).length);
  const total = counts.reduce((s, c) => s + c, 0);
  const values = counts.map((c) => -c / total);
  for (const degree of [0, 1]) {
    const fromFile = bigradedBetti(rivetPresentation(points.text, { degree }));
    const here = bigradedBetti(functionRipsPresentation(pointCloud(rows), values, { degree }));
    close(grades(fromFile), grades(here), `points H${degree}`);
    assert.deepEqual(Array.from(fromFile.hilbert), Array.from(here.hilbert));
  }
  const p0 = bigradedBetti(rivetPresentation(points.text, { degree: points.degree }));
  assert.deepEqual([p0.b0.length / 2, p0.b1.length / 2, p0.b2.length / 2], [10, 11, 2]);
  // The two clusters are one component from r = 1.055 with the two points between them, from 1.803 without.
  assert.equal(fmt(p0.ys[p0.ys.length - 3]!), "1.055");
  assert.equal(fmt(p0.ys[p0.ys.length - 1]!), "1.803");

  // The bifiltration: its cells built here, the multicritical triangle with two grades.
  const bifiltration = preset("bifiltration");
  const cells: [number[], number[]][] = [];
  const text = bifiltration.text.split("\n").filter((l) => /^\d/.test(l));
  for (const l of text) {
    const [s, g] = l.split(";").map((x) => x.trim().split(/\s+/).map(Number));
    cells.push([s!, g!]);
  }
  const index = new Map(cells.map(([s], i) => [s.join(","), i]));
  const facetsOf = (s: number[]) =>
    s.length === 1 ? [] : s.map((_, i) => index.get(s.filter((__, j) => j !== i).join(","))!);
  const b = bifiltrationPresentation(
    {
      dims: Uint8Array.from(cells.map(([s]) => s.length - 1)),
      grades: Float64Array.from(cells.flatMap(([, g]) => g)),
      gradeOffsets: Uint32Array.from(
        [0, ...cells.map(([, g]) => g.length / 2)].map((_, i, a) =>
          a.slice(0, i + 1).reduce((x, y) => x + y, 0),
        ),
      ),
      offsets: Uint32Array.from(
        [0, ...cells.map(([s]) => facetsOf(s).length)].map((_, i, a) =>
          a.slice(0, i + 1).reduce((x, y) => x + y, 0),
        ),
      ),
      facets: Uint32Array.from(cells.flatMap(([s]) => facetsOf(s))),
    },
    { degree: 1 },
  );
  const fromFile = bigradedBetti(rivetPresentation(bifiltration.text, { degree: bifiltration.degree }));
  assert.deepEqual(grades(fromFile), grades(bigradedBetti(b)));
  // By hand: the square's loop from (0, 0), filled at (2, 0) and (0, 1); the second loop from (1, 0),
  // filled at (1, 1) and (3, 0); each pair of fillings meets at a relation among relations.
  assert.deepEqual(grades(fromFile), [
    [0, 0, 1, 0],
    [2, 0, 3, 0, 0, 1, 1, 1],
    [2, 1, 3, 1],
  ]);
  assert.deepEqual(Array.from(fromFile.hilbert), [1, 2, 1, 0, 0, 0, 0, 0]);

  // The FIRep: the guide's values (RIVET's example).
  const firep = bigradedBetti(rivetPresentation(preset("firep").text, { degree: 1 }));
  assert.deepEqual(grades(firep), [
    [0, 0],
    [1, 0, 0, 1],
    [1, 1],
  ]);

  // A refusal names its line: the FIRep with a row index past the rank of C0, on line 8 of the preset.
  const bad = preset("firep").text.replace("0 0 ; 0 2", "0 0 ; 0 7");
  assert.equal(bad.split("\n")[7], "0 0 ; 0 7");
  assert.throws(
    () => rivetPresentation(bad, { degree: 1 }),
    (e: unknown) =>
      e instanceof RangeError && e.message === "line 8: row index must be below 3 (the rank of C0), got 7",
  );
});

test("the values figures-two-parameter.cy.ts reads after each control", () => {
  const count = (m: ReturnType<typeof moduleOf>) => [m.betti.b0.length / 2, m.betti.b1.length / 2];
  const circle = moduleOf("circle", DEFAULT_N, DEFAULT_K, 1, DEFAULT_BINS);
  const at = (raw: FiberedBarcode, t: number) =>
    `(${pointAt(raw.point, raw.direction, t)
      .map((v) => fmt(v))
      .join(", ")})`;

  // The angle slider at 45 degrees.
  const turned = fiberedBarcode(circle.presentation, { point: [0.6, 1], angle: 45 });
  const [t45] = barsOf(turned.pairs);
  assert.deepEqual(
    [fmt(t45!.birth), fmt(t45!.death), at(turned, t45!.birth), at(turned, t45!.death)],
    ["-0.188", "0.478", "(0.467, 0.867)", "(0.938, 1.338)"],
  );

  // The arrow key to the right: the point at (0.61, 1).
  const k61 = complexAt(circle.coords, circle.values, 0.61, 1);
  assert.deepEqual([k61.points, k61.edgeCount], [122, 2485]);

  // 20 bins.
  const b20 = moduleOf("circle", DEFAULT_N, DEFAULT_K, 1, 20);
  assert.deepEqual(count(b20), [15, 20]);
  const a20 = augmentedArrangement(b20.presentation);
  assert.deepEqual([a20.anchors.length / 2, a20.cells, a20.templates], [95, 1454, 38]);
  a20.dispose();

  // The figure eight.
  const eight = moduleOf("eight", DEFAULT_N, DEFAULT_K, 1, DEFAULT_BINS);
  assert.deepEqual(count(eight), [25, 38]);
  const a8 = augmentedArrangement(eight.presentation);
  assert.deepEqual([a8.anchors.length / 2, a8.cells, a8.templates], [295, 17731, 166]);
  a8.dispose();

  // k = 20.
  assert.deepEqual(count(moduleOf("circle", DEFAULT_N, 20, 1, DEFAULT_BINS)), [19, 26]);

  // The RIVET presets, in each degree the spec selects.
  const xi = (id: string, degree: number) => {
    const b = bigradedBetti(rivetPresentation(RIVET_PRESETS.find((p) => p.id === id)!.text, { degree }));
    return [b.b0.length / 2, b.b1.length / 2, b.b2.length / 2];
  };
  assert.deepEqual(xi("points", 0), [10, 11, 2]);
  assert.deepEqual(xi("bifiltration", 1), [2, 4, 2]);
  assert.deepEqual(xi("bifiltration", 0), [1, 0, 0]);
  assert.deepEqual(xi("firep", 1), [1, 2, 1]);
});
