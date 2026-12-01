/**
 * Integration test of the k-fold cover complex figure (KFoldMosaicExample.tsx): its own computation
 * (computeKFoldMosaic) through @topolab/tda, checked for what the figure draws and states: k = 1 is the alpha complex,
 * `mosaicVertices` are sorted k-subsets, every face of a simplex is in the complex and enters no later, the cutoff
 * keeps exactly the simplices valued at most maxSquaredRadius, and the default view.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import * as tda from "@topolab/tda";
import {
  DEFAULT_K,
  DEFAULT_T,
  KFOLD_POINTS,
  K_CHOICES,
  OUTLIER_INDEX,
  computeKFoldMosaic,
  defaultVertex,
} from "../../src/tda-docs/examples/k-fold-mosaic-example.ts";
import { cellsByDim } from "../../src/tda-docs/examples/live-figure.ts";

await tda.load();

const key = (vs: number[]) => vs.join("-");

test("k = 1 is the alpha complex: the same simplices with the same values", () => {
  const alpha = cellsByDim(tda.alphaComplex(tda.pointCloud(KFOLD_POINTS)));
  const res = computeKFoldMosaic(tda, 1, Infinity);
  const asMap = (cells: { vertices: number[]; value: number }[][]) =>
    new Map(cells.flat().map((c) => [key(c.vertices), c.value]));
  const a = asMap(alpha);
  const k = asMap(
    res.cells.map((cs) =>
      cs.map((c) => ({
        ...c,
        vertices: c.vertices.map((v) => res.mosaicVertices[v]![0]!).sort((x, y) => x - y),
      })),
    ),
  );
  assert.equal(k.size, a.size);
  for (const [s, v] of a) assert.equal(k.get(s), v, s);
  assert.deepEqual(
    res.mosaicVertices,
    KFOLD_POINTS.map((_, i) => [i]),
  );
});

test("mosaicVertices are distinct sorted k-subsets; every face of a simplex is present and enters no later", () => {
  for (const k of K_CHOICES) {
    const res = computeKFoldMosaic(tda, k, Infinity);
    const seen = new Set<string>();
    for (const s of res.mosaicVertices) {
      assert.equal(s.length, k);
      for (let i = 1; i < s.length; i++) assert.ok(s[i - 1]! < s[i]!);
      assert.ok(s.every((i) => i >= 0 && i < KFOLD_POINTS.length));
      seen.add(key(s));
    }
    assert.equal(seen.size, res.mosaicVertices.length);
    const value = new Map(res.cells.flat().map((c) => [key(c.vertices), c.value]));
    for (const c of res.cells.flat()) {
      assert.ok(c.vertices.every((v) => v < res.mosaicVertices.length));
      if (c.vertices.length < 2) continue;
      for (let drop = 0; drop < c.vertices.length; drop++) {
        const face = key(c.vertices.filter((_, i) => i !== drop));
        assert.ok(value.has(face), `k=${k}: face ${face} of ${key(c.vertices)}`);
        assert.ok(value.get(face)! <= c.value);
      }
    }
  }
});

test("maxSquaredRadius keeps exactly the simplices valued at most it", () => {
  for (const k of K_CHOICES) {
    const all = computeKFoldMosaic(tda, k, Infinity).cells.flat();
    for (const t of [0.1, 0.2, 0.45, 1.05]) {
      const cut = computeKFoldMosaic(tda, k, t).cells.flat();
      assert.deepEqual(
        cut.map((c) => key(c.vertices)).sort(),
        all
          .filter((c) => c.value <= t)
          .map((c) => key(c.vertices))
          .sort(),
        `k=${k} t=${t}`,
      );
    }
  }
});

test("the default view, and the vertex marked first holds the interior point from k = 2 on", () => {
  const res = computeKFoldMosaic(tda, DEFAULT_K, DEFAULT_T);
  assert.deepEqual(res.counts, [38, 88, 58, 8]);
  assert.equal(res.mosaicVertices.length, 67);
  for (const k of [2, 3, 4]) {
    const r = computeKFoldMosaic(tda, k, DEFAULT_T);
    const v = defaultVertex(r);
    assert.ok(v !== null && r.mosaicVertices[v]!.includes(OUTLIER_INDEX), `k=${k}`);
  }
  // At k = 1 the vertices are the points themselves.
  const one = computeKFoldMosaic(tda, 1, DEFAULT_T);
  assert.equal(one.counts[0], KFOLD_POINTS.length);
});

test("the complex's diagram is kFoldCoverPersistence's", () => {
  for (const k of K_CHOICES) {
    const c = tda.kFoldCoverComplex(tda.pointCloud(KFOLD_POINTS), { k });
    const D = tda.kFoldCoverPersistence(tda.pointCloud(KFOLD_POINTS), { k });
    assert.deepEqual(
      tda.persistence(c).pairs.map((p) => Array.from(p)),
      D.pairs.map((p) => Array.from(p)),
    );
  }
});
