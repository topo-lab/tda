/**
 * Unit tests of the commutative ladders figure's pure helpers (src/tda-docs/examples/ladder-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  CENTER_POINT,
  EDGE_LENGTHS,
  OCTAGON_POINTS,
  PRESET_CONFIGS,
  cloudPoints,
  complexAtVertex,
  dimAtVertex,
  formatDimVector,
  matchingPreset,
  plainFiltration,
  plainSummands,
  type LadderPresetId,
  type PlainLadderFiltration,
  type PlainSummand,
} from "../../src/tda-docs/examples/ladder-example.ts";

const PRESET_IDS: readonly LadderPresetId[] = ["square", "triangle", "center", "all"];

test("OCTAGON_POINTS, CENTER_POINT, EDGE_LENGTHS, and PRESET_CONFIGS invariants", () => {
  assert.equal(OCTAGON_POINTS.length, 8);
  assert.deepEqual(CENTER_POINT, [0, 0]);

  for (let i = 0; i < 8; i++) {
    const [x, y] = OCTAGON_POINTS[i]!;
    const angle = (2 * Math.PI * i) / 8;
    assert.ok(Math.abs(x - Math.cos(angle)) < 1e-4, `point ${i} x`);
    assert.ok(Math.abs(y - Math.sin(angle)) < 1e-4, `point ${i} y`);
    assert.equal(Math.round(x * 1e4) / 1e4, x);
    assert.equal(Math.round(y * 1e4) / 1e4, y);
  }

  // Strictly increasing positive edge lengths separating the octagon's geometric scales.
  assert.equal(EDGE_LENGTHS.length, 4);
  for (let i = 0; i < EDGE_LENGTHS.length; i++) {
    assert.ok(EDGE_LENGTHS[i]! > 0);
    if (i > 0) assert.ok(EDGE_LENGTHS[i]! > EDGE_LENGTHS[i - 1]!);
  }
  const dist = (a: readonly [number, number], b: readonly [number, number]) =>
    Math.hypot(a[0] - b[0], a[1] - b[1]);
  assert.ok(dist(OCTAGON_POINTS[0]!, OCTAGON_POINTS[1]!) < EDGE_LENGTHS[0]!); // adjacent octagon edge in col 1
  assert.ok(dist(OCTAGON_POINTS[0]!, CENTER_POINT) > EDGE_LENGTHS[0]!); // center isolated at col 1
  assert.ok(dist(OCTAGON_POINTS[0]!, CENTER_POINT) < EDGE_LENGTHS[1]!); // center connects at col 2
  assert.ok(dist(OCTAGON_POINTS[0]!, OCTAGON_POINTS[2]!) > EDGE_LENGTHS[0]!);
  assert.ok(dist(OCTAGON_POINTS[0]!, OCTAGON_POINTS[2]!) < EDGE_LENGTHS[1]!); // square edge enters at col 2
  assert.ok(dist(OCTAGON_POINTS[0]!, OCTAGON_POINTS[3]!) > EDGE_LENGTHS[1]!);
  assert.ok(dist(OCTAGON_POINTS[0]!, OCTAGON_POINTS[3]!) < EDGE_LENGTHS[2]!); // 3-step chord enters at col 3
  assert.ok(dist(OCTAGON_POINTS[0]!, OCTAGON_POINTS[4]!) > EDGE_LENGTHS[2]!);
  assert.ok(dist(OCTAGON_POINTS[0]!, OCTAGON_POINTS[4]!) < EDGE_LENGTHS[3]!); // diameter enters at col 4

  for (const id of PRESET_IDS) {
    const cfg = PRESET_CONFIGS[id];
    assert.equal(cfg.keep.length, cfg.withCenter ? 9 : 8, `preset ${id} keep length`);
  }
});

test("cloudPoints: returns 8 octagon points or 9 with CENTER_POINT without mutating OCTAGON_POINTS", () => {
  const withoutCenter = cloudPoints(false);
  assert.equal(withoutCenter.length, 8);
  assert.deepEqual(withoutCenter, OCTAGON_POINTS);

  const withCenter = cloudPoints(true);
  assert.equal(withCenter.length, 9);
  assert.deepEqual(withCenter.slice(0, 8), OCTAGON_POINTS);
  assert.deepEqual(withCenter[8], CENTER_POINT);
  assert.equal(OCTAGON_POINTS.length, 8);
});

test("matchingPreset: identifies every named preset and returns null for custom or mismatched configs", () => {
  for (const id of PRESET_IDS) {
    const cfg = PRESET_CONFIGS[id];
    assert.equal(matchingPreset(cfg.withCenter, cfg.keep), id);
  }

  // Flipping one flag breaks the match.
  const modifiedSquare = [...PRESET_CONFIGS.square.keep];
  modifiedSquare[1] = true;
  assert.equal(matchingPreset(false, modifiedSquare), null);

  // Wrong withCenter flag, wrong length, empty, or all-false.
  assert.equal(matchingPreset(true, PRESET_CONFIGS.square.keep), null);
  assert.equal(matchingPreset(false, PRESET_CONFIGS.center.keep), null);
  assert.equal(matchingPreset(false, []), null);
  assert.equal(matchingPreset(false, new Array<boolean>(8).fill(false)), null);
});

test("plainFiltration: copies typed arrays into independent plain arrays, including empty input", () => {
  const offsets = Uint32Array.of(0, 1, 2, 4);
  const vertices = Uint32Array.of(0, 1, 0, 1);
  const lower = Uint32Array.of(1, 0, 0);
  const upper = Uint32Array.of(1, 1, 2);

  const plain = plainFiltration({ n: 4, offsets, vertices, lower, upper });
  assert.equal(plain.n, 4);
  assert.ok(Array.isArray(plain.offsets));
  assert.ok(Array.isArray(plain.vertices));
  assert.ok(Array.isArray(plain.lower));
  assert.ok(Array.isArray(plain.upper));
  assert.deepEqual(plain, {
    n: 4,
    offsets: [0, 1, 2, 4],
    vertices: [0, 1, 0, 1],
    lower: [1, 0, 0],
    upper: [1, 1, 2],
  });

  // Mutating the source typed arrays does not affect the plain copy.
  offsets[1] = 99;
  lower[0] = 4;
  assert.equal(plain.offsets[1], 1);
  assert.equal(plain.lower[0], 1);

  // Empty filtration.
  const empty = plainFiltration({
    n: 4,
    offsets: Uint32Array.of(0),
    vertices: new Uint32Array(0),
    lower: new Uint32Array(0),
    upper: new Uint32Array(0),
  });
  assert.deepEqual(empty, { n: 4, offsets: [0], vertices: [], lower: [], upper: [] });
});

test("plainSummands: classifies coupled, upper, lower, and non-interval summands and copies dim vectors", () => {
  assert.deepEqual(plainSummands([]), []);

  const dv = Uint32Array.of(0, 1, 1, 0, 1, 1, 0, 0);
  const result = plainSummands([
    {
      name: "[1,2]_2 ⊔ [2,3]_1",
      cl4Name: "[1,2]_2 ⊔ [2,3]_1",
      multiplicity: 1,
      interval: { upper: [1, 2], lower: [2, 3] },
      dimensionVector: dv,
    },
    {
      name: "[1,1]_2",
      cl4Name: "[1,1]_2",
      multiplicity: 2,
      interval: { upper: [1, 1], lower: null },
      dimensionVector: Uint32Array.of(0, 0, 0, 0, 1, 0, 0, 0),
    },
    {
      name: "[2,3]_1",
      cl4Name: "[2,3]_1",
      multiplicity: 1,
      interval: { upper: null, lower: [2, 3] },
      dimensionVector: Uint32Array.of(0, 1, 1, 0, 0, 0, 0, 0),
    },
    {
      name: "N1",
      cl4Name: "N1",
      multiplicity: 1,
      interval: null,
      dimensionVector: Uint32Array.of(0, 1, 1, 0, 1, 2, 1, 0),
    },
  ]);

  assert.deepEqual(
    result.map((s) => ({ kind: s.kind, upper: s.upper, lower: s.lower, mult: s.multiplicity })),
    [
      { kind: "coupled", upper: [1, 2], lower: [2, 3], mult: 1 },
      { kind: "upper", upper: [1, 1], lower: null, mult: 2 },
      { kind: "lower", upper: null, lower: [2, 3], mult: 1 },
      { kind: "non-interval", upper: null, lower: null, mult: 1 },
    ],
  );
  assert.ok(Array.isArray(result[0]!.dimensionVector));
  dv[0] = 9;
  assert.equal(result[0]!.dimensionVector[0], 0);
});

test("complexAtVertex: filters simplices by row and column, skips enter=0 and >2-simplices", () => {
  // Simplices: v0, v1, v2, e(0,1), e(1,2), e(0,2), t(0,1,2), and a 3-simplex (0,1,2,3).
  const f: PlainLadderFiltration = {
    n: 4,
    offsets: [0, 1, 2, 3, 5, 7, 9, 12, 16],
    vertices: [0, 1, 2, 0, 1, 1, 2, 0, 2, 0, 1, 2, 0, 1, 2, 3],
    lower: [1, 1, 0, 2, 0, 0, 0, 0],
    upper: [1, 1, 1, 1, 2, 2, 3, 4],
  };

  // Col 0 has nothing (columns are 1-based).
  assert.deepEqual(complexAtVertex(f, 0, 1), { vertices: [], edges: [], triangles: [] });
  assert.deepEqual(complexAtVertex(f, 0, 2), { vertices: [], edges: [], triangles: [] });

  // Lower row (row 1): col 1 has v0, v1; col 2 adds e(0,1); col 4 unchanged.
  assert.deepEqual(complexAtVertex(f, 1, 1), { vertices: [0, 1], edges: [], triangles: [] });
  assert.deepEqual(complexAtVertex(f, 2, 1), { vertices: [0, 1], edges: [[0, 1]], triangles: [] });
  assert.deepEqual(complexAtVertex(f, 4, 1), { vertices: [0, 1], edges: [[0, 1]], triangles: [] });

  // Upper row (row 2): col 1 has 3 vertices + 1 edge; col 2 adds 2 edges; col 3 adds triangle;
  // col 4 ignores the 3-simplex (len = 4).
  assert.deepEqual(complexAtVertex(f, 1, 2), { vertices: [0, 1, 2], edges: [[0, 1]], triangles: [] });
  assert.deepEqual(complexAtVertex(f, 2, 2), {
    vertices: [0, 1, 2],
    edges: [
      [0, 1],
      [1, 2],
      [0, 2],
    ],
    triangles: [],
  });
  assert.deepEqual(complexAtVertex(f, 3, 2), {
    vertices: [0, 1, 2],
    edges: [
      [0, 1],
      [1, 2],
      [0, 2],
    ],
    triangles: [[0, 1, 2]],
  });
  assert.deepEqual(complexAtVertex(f, 4, 2), complexAtVertex(f, 3, 2));

  // Empty filtration.
  const empty: PlainLadderFiltration = { n: 4, offsets: [0], vertices: [], lower: [], upper: [] };
  assert.deepEqual(complexAtVertex(empty, 4, 2), { vertices: [], edges: [], triangles: [] });
});

test("dimAtVertex: sums dimensionVector * multiplicity across summands and handles edge cases", () => {
  assert.equal(dimAtVertex([], 4, 1, 1), 0);

  const summands: readonly PlainSummand[] = [
    {
      name: "[1,1]_1",
      cl4Name: "[1,1]_1",
      multiplicity: 3,
      upper: null,
      lower: [1, 1],
      dimensionVector: [1, 0, 0, 0, 0, 0, 0, 0],
      kind: "lower",
    },
    {
      name: "[1,4]_2 ⊔ [1,4]_1",
      cl4Name: "[1,4]_2 ⊔ [1,4]_1",
      multiplicity: 1,
      upper: [1, 4],
      lower: [1, 4],
      dimensionVector: [1, 1, 1, 1, 1, 1, 1, 1],
      kind: "coupled",
    },
    {
      name: "N1",
      cl4Name: "N1",
      multiplicity: 2,
      upper: null,
      lower: null,
      dimensionVector: [0, 0, 0, 0, 0, 2, 0, 0],
      kind: "non-interval",
    },
  ];

  // Lower row (row 1): col 1 = 3*1 + 1*1 = 4; cols 2..4 = 1.
  assert.equal(dimAtVertex(summands, 4, 1, 1), 4);
  assert.equal(dimAtVertex(summands, 4, 2, 1), 1);
  assert.equal(dimAtVertex(summands, 4, 4, 1), 1);

  // Upper row (row 2): col 1 = 1; col 2 = 1 + 2*2 = 5; col 4 = 1.
  assert.equal(dimAtVertex(summands, 4, 1, 2), 1);
  assert.equal(dimAtVertex(summands, 4, 2, 2), 5);
  assert.equal(dimAtVertex(summands, 4, 4, 2), 1);

  // Out-of-bounds index safely returns 0.
  assert.equal(dimAtVertex(summands, 4, 9, 2), 0);
});

test("formatDimVector: prints [upper/lower] for CL(n) including n=4, n=1, and n=0", () => {
  assert.equal(formatDimVector([0, 1, 1, 0, 1, 1, 0, 0], 4), "[1100/0110]");
  assert.equal(formatDimVector([1, 1, 1, 1, 1, 1, 1, 1], 4), "[1111/1111]");
  assert.equal(formatDimVector([0, 1, 1, 0, 1, 2, 1, 0], 4), "[1210/0110]");
  assert.equal(formatDimVector([1, 2], 1), "[2/1]");
  assert.equal(formatDimVector([], 0), "[/]");
});
