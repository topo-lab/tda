/**
 * Experimental: volume-optimal cycles (merge-tree / Alexander duality).
 * Obayashi 2018 §5 — clean-room MIT, no HomCloud code.
 */
import { describe, test } from 'node:test';
import assert from 'node:assert';
import { readFileSync, existsSync, writeFileSync, mkdtempSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { spawnSync } from 'node:child_process';
import { load, alphaComplex, persistence, volumeOptimalCycles, materialize, flatten } from '@topolab/tda-wasm';

// volumeOptimalCycles takes the complex as typed arrays and returns typed
// arrays (VolumeOptimalCycles); these checks were written for Simplex[] in
// and objects out, so the calls go through flatten() and materialize(). The
// 0.2 ambientDim n is `dim: n - 1`, the homology dimension; the objects carry
// `dim` (was `dimension`) and no `method` (it was always "merge_tree").
// Expected values are unchanged.
await load();
const asComplex = (simplices) => (Array.isArray(simplices) ? flatten(simplices) : simplices);
const mergeTree = (simplices, ambientDim) =>
  materialize(volumeOptimalCycles(asComplex(simplices), { dim: ambientDim - 1 }));
const singleCycle = (simplices, ambientDim, birth, death) =>
  materialize(volumeOptimalCycles(asComplex(simplices), { dim: ambientDim - 1, pair: [birth, death] }))[0];
/** The pairs of H_k of a diagram as { birth, death } objects. */
const pairsOf = (diagram, k) => {
  const p = diagram.pairs[k] ?? new Float64Array(0);
  const out = [];
  for (let i = 0; i < p.length; i += 2) out.push({ dimension: k, birth: p[i], death: p[i + 1] });
  return out;
};
/** An unweighted point cloud from [x, y, z] rows. */
const cloud3 = (rows) => ({ coords: Float64Array.from(rows.flat()), d: 3 });

const __dirname = dirname(fileURLToPath(import.meta.url));
const FIXTURE_DIR = process.env.TDA_HOMCLOUD_ORACLE_DIR || join(__dirname, 'fixtures', 'homcloud_volume_optimal');

function loadFixture(name) {
  const path = join(FIXTURE_DIR, name);
  assert.ok(existsSync(path), `missing fixture ${path}`);
  return JSON.parse(readFileSync(path, 'utf8'));
}

function matchPair(ours, birth, death, tol = 1e-9) {
  return ours.find(
    (r) =>
      r.found &&
      Math.abs(r.birth - birth) <= tol &&
      Math.abs(r.death - death) <= tol
  );
}

const HOMCLOUD_PY_CANDIDATES = [
  process.env.HOMCLOUD_PYTHON,
  'python3',
  'python',
].filter(Boolean);

function runHomCloudScript(scriptBody) {
  const temporary = mkdtempSync(join(tmpdir(), 'tda-homcloud-'));
  const scriptPath = join(temporary, 'oracle.py');
  let diagnostic = '';
  try {
    writeFileSync(scriptPath, scriptBody);
    for (const py of HOMCLOUD_PY_CANDIDATES) {
      const r = spawnSync(py, [scriptPath], { encoding: 'utf8' });
      if (r.status === 0 && r.stdout) {
        return { py, stdout: r.stdout.trim(), stderr: (r.stderr || '').trim() };
      }
      diagnostic += `${py}: ${r.stderr || r.error || r.status}\n`;
      if (process.env.HOMCLOUD_PYTHON) break;
    }
  } finally { rmSync(temporary, {recursive:true,force:true}); }
  if (process.env.HOMCLOUD_PYTHON) {
    throw new Error(`Explicit HomCloud oracle failed:\n${diagnostic}`);
  }
  return null;
}

describe('volumeOptimalCycles (experimental)', () => {
  test('triangle cavity in R^2: non-empty cycle vertices for the long H1', () => {
    const simplices = [
      { vertices: [0], filtration: 0 },
      { vertices: [1], filtration: 0 },
      { vertices: [2], filtration: 0 },
      { vertices: [0, 1], filtration: 1 },
      { vertices: [1, 2], filtration: 1 },
      { vertices: [0, 2], filtration: 2 },
      { vertices: [0, 1, 2], filtration: 3 },
    ];

    const pairs = pairsOf(persistence(flatten(simplices)), 1)
      .filter((p) => Number.isFinite(p.death));
    assert.ok(pairs.length >= 1, 'expected a finite H1 pair');
    const longest = pairs.reduce((a, b) =>
      (b.death - b.birth) > (a.death - a.birth) ? b : a
    );

    const cycle = singleCycle(
      simplices, /*ambientDim=*/2, longest.birth, longest.death
    );
    assert.strictEqual(cycle.found, true);
    assert.strictEqual('method' in cycle, false);
    assert.strictEqual(cycle.dim, 1);
    assert.ok(cycle.cycleVertices.length >= 3, 'cycle vertices should be non-empty');
    assert.deepStrictEqual(cycle.cycleVertices, [0, 1, 2]);
  });

  test('tetrahedron cavity in R^3: H2 cycle uses all four vertices', () => {
    const simplices = [
      { vertices: [0], filtration: 0 },
      { vertices: [1], filtration: 0 },
      { vertices: [2], filtration: 0 },
      { vertices: [3], filtration: 0 },
      { vertices: [0, 1], filtration: 1 },
      { vertices: [0, 2], filtration: 1 },
      { vertices: [0, 3], filtration: 1 },
      { vertices: [1, 2], filtration: 1 },
      { vertices: [1, 3], filtration: 1 },
      { vertices: [2, 3], filtration: 1 },
      { vertices: [0, 1, 2], filtration: 2 },
      { vertices: [0, 1, 3], filtration: 2 },
      { vertices: [0, 2, 3], filtration: 2 },
      { vertices: [1, 2, 3], filtration: 3 },
      { vertices: [0, 1, 2, 3], filtration: 4 },
    ];

    const all = mergeTree(simplices, 3);
    assert.ok(all.length >= 1);
    const hit = all.find((r) => r.found && r.dim === 2);
    assert.ok(hit, 'expected an H2 volume-optimal cycle');
    assert.deepStrictEqual(hit.cycleVertices, [0, 1, 2, 3]);
    assert.ok(hit.volumeSimplices.length >= 1);
  });

  test('square two triangles: two H1 volume-optimal cycles', () => {
    const simplices = [
      { vertices: [0], filtration: 0 },
      { vertices: [1], filtration: 0 },
      { vertices: [2], filtration: 0 },
      { vertices: [3], filtration: 0 },
      { vertices: [0, 1], filtration: 1 },
      { vertices: [1, 2], filtration: 1 },
      { vertices: [2, 3], filtration: 1 },
      { vertices: [3, 0], filtration: 1 },
      { vertices: [0, 2], filtration: 1.5 },
      { vertices: [0, 1, 2], filtration: 2 },
      { vertices: [0, 2, 3], filtration: 3 },
    ];
    const all = mergeTree(simplices, 2);
    assert.strictEqual(all.length, 2);
    const small = matchPair(all, 1.5, 2.0);
    const large = matchPair(all, 1.0, 3.0);
    assert.ok(small);
    assert.ok(large);
    assert.deepStrictEqual(small.cycleVertices, [0, 1, 2]);
    assert.deepStrictEqual(large.cycleVertices, [0, 1, 2, 3]);
  });

  test('empty / no-pair / tolerance paths', () => {
    assert.deepStrictEqual(
      mergeTree([], 2),
      []
    );

    const edgeOnly = [
      { vertices: [0], filtration: 0 },
      { vertices: [1], filtration: 0 },
      { vertices: [0, 1], filtration: 1 },
    ];
    assert.deepStrictEqual(
      mergeTree(edgeOnly, 2),
      []
    );
    const miss = singleCycle(edgeOnly, 2, 0, 1);
    assert.strictEqual(miss.found, false);
    assert.deepStrictEqual(miss.cycleVertices, []);

    const triangle = [
      { vertices: [0], filtration: 0 },
      { vertices: [1], filtration: 0 },
      { vertices: [2], filtration: 0 },
      { vertices: [0, 1], filtration: 1 },
      { vertices: [1, 2], filtration: 1 },
      { vertices: [0, 2], filtration: 2 },
      { vertices: [0, 1, 2], filtration: 3 },
    ];
    const near = singleCycle(triangle, 2, 2 + 5e-10, 3 - 5e-10);
    assert.strictEqual(near.found, true);
    assert.deepStrictEqual(near.cycleVertices, [0, 1, 2]);
  });

  test('zero-persistence (n-1) pair is not emitted', () => {
    // Last edge and triangle share filtration 2: the only H1 pair has
    // birth = death. The merge tree may walk through that link, but the
    // API must not report it as a volume-optimal cycle (same guard as the
    // sphere_3d diagram test below, on a hand-sized complex).
    const triangle = [
      { vertices: [0], filtration: 0 },
      { vertices: [1], filtration: 0 },
      { vertices: [2], filtration: 0 },
      { vertices: [0, 1], filtration: 1 },
      { vertices: [1, 2], filtration: 1 },
      { vertices: [0, 2], filtration: 2 },
      { vertices: [0, 1, 2], filtration: 2 },
    ];
    const cycles = mergeTree(triangle, 2);
    assert.strictEqual(
      cycles.length,
      0,
      `expected no positive-lifetime pair, got ${cycles.length}`
    );
    const miss = singleCycle(triangle, 2, 2, 2);
    assert.strictEqual(miss.found, false);
  });

  test('error paths: empty single-query, bad dim (ambientDim 0), non-finite death', () => {
    assert.throws(
      () => singleCycle([], 2, 0, 1),
      { name: 'RangeError', message: 'complex must hold at least one simplex to find the cycle of a pair' }
    );
    assert.throws(
      () => mergeTree(
        [{ vertices: [0], filtration: 0 }], 0
      ),
      { name: 'RangeError', message: 'dim must be an integer from 0 to 2147483646, got -1' }
    );
    assert.throws(
      () => singleCycle(
        [{ vertices: [0], filtration: 0 }], 2, 0, Number.POSITIVE_INFINITY
      ),
      { name: 'RangeError', message: 'pair[1] must be finite, got Infinity' }
    );
  });

  test('persistence still returns the diagram only', () => {
    const simplices = [
      { vertices: [0], filtration: 0 },
      { vertices: [1], filtration: 0 },
      { vertices: [0, 1], filtration: 1 },
    ];
    const diagram = persistence(flatten(simplices));
    // { pairs, scale, coeff }: [birth, death, …] per dimension, nothing else
    assert.deepStrictEqual(Object.keys(diagram), ['pairs', 'scale', 'coeff']);
    assert.ok(diagram.pairs.every((p) => p instanceof Float64Array && p.length % 2 === 0));
    const pairs = diagram.pairs.flatMap((_, k) => pairsOf(diagram, k));
    assert.ok(pairs.length >= 1);
    for (const p of pairs) {
      assert.ok('dimension' in p && 'birth' in p && 'death' in p);
      assert.ok(!('cycleVertices' in p));
    }
  });
});

describe('HomCloud fixture comparison (always-on, no HomCloud required)', () => {
  for (const file of [
    'triangle_cavity_r2.json',
    'tetrahedron_cavity_r3.json',
    'square_two_triangles_r2.json',
  ]) {
    test(`WASM merge-tree matches fixture ${file}`, () => {
      const fix = loadFixture(file);
      assert.strictEqual(fix.source, 'homcloud');
      assert.ok(Array.isArray(fix.pairs) && fix.pairs.length >= 1);
      const simplices = fix.filtration.simplices;
      const ours = mergeTree(
        simplices, fix.ambient_dim
      );
      assert.strictEqual(
        ours.filter((r) => r.found).length,
        fix.pairs.length,
        'pair count mismatch'
      );
      for (const expected of fix.pairs) {
        const hit = matchPair(ours, expected.birth, expected.death);
        assert.ok(
          hit,
          `missing pair birth=${expected.birth} death=${expected.death}`
        );
        assert.strictEqual(hit.dim, expected.degree);
        assert.deepStrictEqual(
          hit.cycleVertices,
          expected.boundary_vertex_indexes
        );
      }
    });
  }

  test('alpha tetrahedron cloud: merge-tree sanity on our alpha builder', () => {
    const fix = loadFixture('alpha_tetrahedron_phtrees.json');
    // unweighted: no weights option
    const alpha = { simplices: materialize(alphaComplex(cloud3(fix.point_cloud))) };
    assert.ok(alpha.simplices.length > 0);
    assert.ok(
      alpha.simplices.every((s) => Number.isFinite(s.filtration)),
      'alpha filtrations must be finite'
    );
    const cycles = mergeTree(
      alpha.simplices, /*ambientDim=*/3
    );
    const h2 = cycles.filter((r) => r.found && r.dim === 2);
    assert.ok(h2.length >= 1, 'expected >=1 H2 volume-optimal cycle from alpha');
    const covering = h2.find((r) => {
      const set = new Set(r.cycleVertices);
      return [0, 1, 2, 3].every((v) => set.has(v));
    });
    assert.ok(covering, 'expected a cycle using vertices 0,1,2,3');
    // Squared-filtration caveat vs HomCloud PHTrees birth/death times.
    assert.strictEqual(fix.squared_filtration_caveat, true);
    assert.deepStrictEqual(
      covering.cycleVertices.slice().sort((a, b) => a - b),
      fix.pairs[0].boundary_vertex_indexes
    );
  });
});

describe('optional live HomCloud oracle (skip if missing)', () => {
  test('live HomCloud optimal_volume agrees with fixtures when available', (t) => {
    const result = runHomCloudScript(`import json, math, sys
try:
    import homcloud.interface as hc
    from importlib.metadata import version
    ver = version("homcloud")
except Exception as e:
    print("SKIP:" + str(e))
    sys.exit(0)

def verts(ov):
    pts = None
    for kwargs in ({"by":"vindexes"}, {"by":"vertex_indexes"}, {}):
        try:
            pts = ov.boundary_points(**kwargs) if kwargs else ov.boundary_points()
            break
        except TypeError:
            continue
    if pts is None:
        pts = ov.boundary_points_symbols()
    return sorted({int(p) for p in pts})

simp = {(0,):0.0,(1,):0.0,(2,):0.0,(0,1):1.0,(1,2):1.0,(0,2):2.0,(0,1,2):3.0}
pd = hc.PDList.from_simplicial_levelset(simp, save_boundary_map=True).dth_diagram(1)
pair = [p for p in pd.pairs() if math.isfinite(p.death)][0]
ov = pair.optimal_volume()
print(json.dumps({"version": ver, "birth": float(pair.birth), "death": float(pair.death),
                  "boundary_vertex_indexes": verts(ov)}))
`)
    if (!result || result.stdout.startsWith('SKIP:')) {
      t.skip(result ? result.stdout : 'HomCloud Python not found');
      return;
    }
    const live = JSON.parse(result.stdout);
    const expected = loadFixture('triangle_cavity_r2.json').pairs[0];
    assert.strictEqual(live.birth, expected.birth);
    assert.strictEqual(live.death, expected.death);
    assert.deepStrictEqual(live.boundary_vertex_indexes, expected.boundary_vertex_indexes);
  });

  test('live HomCloud PHTrees alpha tetrahedron (skip if missing)', (t) => {
    const result = runHomCloudScript(`import json, math, sys
try:
    import homcloud.interface as hc
except Exception as e:
    print("SKIP:" + str(e))
    sys.exit(0)
pc = hc.example_data("tetrahedron")
pdlist = hc.PDList.from_alpha_filtration(pc, save_boundary_map=True, save_phtrees=True, squared=True)
pd = pdlist.dth_diagram(2)
trees = pd.load_phtrees()
out = []
for b, d in zip(pd.births.tolist(), pd.deaths.tolist()):
    if not math.isfinite(d):
        continue
    node = trees.pair_node_nearest_to(float(b), float(d))
    out.append({
        "birth": float(node.birth_time()),
        "death": float(node.death_time()),
        "boundary_vertex_indexes": sorted({int(s) for s in node.boundary_points_symbols()}),
    })
print(json.dumps(out))
`)
    if (!result || result.stdout.startsWith('SKIP:')) {
      t.skip(result ? result.stdout : 'HomCloud Python not found');
      return;
    }
    const live = JSON.parse(result.stdout);
    const fix = loadFixture('alpha_tetrahedron_phtrees.json');
    assert.strictEqual(live.length, fix.pairs.length);
    for (let i = 0; i < live.length; i++) {
      assert.deepStrictEqual(
        live[i].boundary_vertex_indexes,
        fix.pairs[i].boundary_vertex_indexes
      );
      assert.ok(Math.abs(live[i].birth - fix.pairs[i].birth) < 1e-6);
      assert.ok(Math.abs(live[i].death - fix.pairs[i].death) < 1e-6);
    }
  });
});

describe('the merge tree reports the diagram, not every merge', () => {
  /**
   * A merge whose (n-1)-face and absorbed n-cell share a filtration value is a
   * zero-persistence pair. It is a real link in the merge tree — a longer-lived
   * pair's optimal volume may descend through it — but it is not a feature, and
   * the persistence diagram does not contain it.
   *
   * On an alpha complex those coincidences are the common case (a non-Gabriel
   * face takes its coface's value), so without the guard this API returned one
   * "volume-optimal cycle" per n-simplex: 507 of them on the sphere fixture
   * below, whose diagram has exactly one finite H2 pair.
   */
  test('every reported pair is a finite positive-lifetime pair of the same filtration', () => {
    const raw = JSON.parse(
      readFileSync(join(__dirname, 'fixtures', 'datasets', 'sphere_3d.json'), 'utf8')
    );
    const complex = { simplices: materialize(alphaComplex({ coords: Float64Array.from(raw.points), d: 3 })) };
    const simplices = complex.simplices.map((s) => ({
      vertices: s.vertices,
      filtration: s.filtration,
    }));

    const diagram = pairsOf(persistence(flatten(simplices), { coeff: 2 }), 2)
      .filter((p) => p.death !== null && p.death > p.birth);
    const cycles = mergeTree(simplices, 3);

    assert.strictEqual(cycles.length, diagram.length,
      `merge tree returned ${cycles.length} pairs, diagram has ${diagram.length}`);
    for (const c of cycles) {
      assert.ok(c.death > c.birth, `zero-persistence pair reported: ${c.birth} ${c.death}`);
      const match = diagram.find(
        (p) => Math.abs(p.birth - c.birth) < 1e-9 && Math.abs(p.death - c.death) < 1e-9
      );
      assert.ok(match, `pair (${c.birth}, ${c.death}) is not in the persistence diagram`);
    }

    // And the one real void keeps a volume that is a strict, non-empty part of
    // the triangulation — the guard must not have emptied it.
    const nCells = simplices.filter((s) => s.vertices.length === 4).length;
    const [void3d] = cycles;
    assert.ok(void3d.volumeSimplices.length > 1);
    assert.ok(void3d.volumeSimplices.length < nCells);
    assert.ok(void3d.cycleSimplices.length > 4);
  });
});

// Results with equal (birth, death) keep the merge tree's creation order (a
// stable sort since 2026-10-15): the filtration is walked from its end, so the
// triangle whose birth edge is last in the filtration order comes first. 80
// copies of one triangle cavity, every fifth born at 1.5 and the rest at 2,
// all dying at 3; std::sort (introsort above ~30 elements) gave another order.
describe('volumeOptimalCycles: order of equal pairs', () => {
  const copies = 80;
  const simplices = [];
  for (let c = 0; c < copies; c++) {
    const [a, b, d] = [3 * c, 3 * c + 1, 3 * c + 2];
    for (const v of [a, b, d]) simplices.push({ vertices: [v], filtration: 0 });
    simplices.push({ vertices: [a, b], filtration: 1 }, { vertices: [b, d], filtration: 1 });
    simplices.push({ vertices: [a, d], filtration: c % 5 === 4 ? 1.5 : 2 }, { vertices: [a, b, d], filtration: 3 });
  }
  const copyOf = (r) => r.volumeSimplices[0][0] / 3;

  test('all pairs: each (birth, death) group in reverse filtration order', () => {
    const want = [];
    for (let c = copies - 1; c >= 0; c--) if (c % 5 === 4) want.push(c);
    for (let c = copies - 1; c >= 0; c--) if (c % 5 !== 4) want.push(c);
    const all = mergeTree(simplices, 2);
    assert.deepStrictEqual(all.map(copyOf), want);
  });

  test('one pair: the first of the equal results', () => {
    assert.strictEqual(copyOf(singleCycle(simplices, 2, 2, 3)), 78);
  });
});
