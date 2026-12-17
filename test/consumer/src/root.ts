/**
 * Every value export of `@topolab/tda`, called the way an application
 * would call it, with the exported types in the annotations. The expected
 * values are the README's examples (pinned by test/readme_examples.test.mjs)
 * or exact by hand.
 */
import {
  alphaComplex,
  alphaPersistence,
  bettiCurve,
  bettiNumbers,
  boxFiltration,
  boxFiltrationPersistence,
  cechComplex,
  cechPersistence,
  chromaticAlphaComplex,
  chromaticSubcomplexIndices,
  coupledAlphaComplex,
  cubicalComplex,
  cubicalPersistence,
  delaunayCechComplex,
  diagramBottleneck,
  diagramWasserstein,
  ellipsoidalCechComplex,
  ellipsoidalCechPersistence,
  ripsTypeEllipsoidComplex,
  ripsTypeEllipsoidPersistence,
  ellipsoids,
  flatten,
  insertOp,
  isLoaded,
  orderKDelaunayMosaic,
  orderKDelaunayMosaicPersistence,
  load,
  materialize,
  persistence,
  persistenceImage,
  persistenceLandscape,
  pointCloud,
  removeOp,
  ripsComplex,
  ripsPersistence,
  version,
  vineyard,
  cubicalVineyard,
  ripsVineyard,
  volumeOptimalCycles,
  wingComplex,
  wingPersistence,
  wings,
  witnessComplex,
  zigzagPersistence,
  type AlphaComplexOptions,
  type AlphaPersistence,
  type BoxFiltration,
  type BoxFiltrationOptions,
  type BuilderPersistence,
  type CechComplexOptions,
  type Complex,
  type ComplexLike,
  type ChromaticAlphaComplexOptions,
  type ChromaticAlphaLayers,
  type ChromaticAlphaLayersOptions,
  type CoupledAlphaComplexOptions,
  type CubicalComplex,
  type CubicalPersistenceOptions,
  type Diagram,
  type DiagramMatching,
  type DiagramWassersteinOptions,
  type DistanceMatrix,
  type EllipsoidalCechPersistenceOptions,
  type EllipsoidGeometry,
  type RipsTypeEllipsoidComplexOptions,
  type ComplexWithOptionalProjection,
  type Grid,
  type ImageBounds,
  type InsertOp,
  type OrderKDelaunayMosaic,
  type PersistenceImage,
  type PersistenceImageOptions,
  type PersistenceLandscapeOptions,
  type PersistenceOptions,
  type PointCloud,
  type RemoveOp,
  type RipsComplexOptions,
  type RipsPersistence,
  type RipsPersistenceOptions,
  type RipsRepresentative,
  type Scale,
  type Simplex,
  type Vec,
  type VolumeOptimalCycle,
  type Vineyard,
  type VineyardOptions,
  type VineyardRepresentatives,
  type VineyardRepresentativesOptions,
  type CubicalVineyard,
  type RipsVineyard,
  type RipsVineyardOptions,
  type VolumeOptimalCycles,
  type WingGeometry,
  type WingNormalSource,
  type WingPersistenceOptions,
  type WitnessComplexOptions,
  type ZigzagOp,
  type ZigzagPersistence
} from '@topolab/tda';
import { expect, firstPair, same } from './expect.js';

/** Points on an ellipse, rounded to five decimals as in the README (Math.cos and Math.sin can differ in the last bit between engines). */
const round5 = (x: number): number => Math.round(x * 1e5) / 1e5;
const circle = (n: number, rx = 1, ry = rx): number[][] =>
  Array.from({ length: n }, (_, i) => [round5(rx * Math.cos((2 * Math.PI * i) / n)), round5(ry * Math.sin((2 * Math.PI * i) / n))]);
/** The README's ellipse: twelve points with semi-axes 2 and 1 at the irregular angles 2π(i + delta[i]) / 12. */
const delta = [0, 0.09, -0.1, 0.22, 0.15, -0.07, -0.08, 0.11, -0.19, 0, -0.06, 0.01];
const ellipseRows: number[][] = delta.map((d, i) => [round5(2 * Math.cos((2 * Math.PI * (i + d)) / 12)), round5(Math.sin((2 * Math.PI * (i + d)) / 12))]);
/** The README's witnesses: 40 points on the unit circle at the angles 2π(i + 0.3 u) / 40, u from Park–Miller (seed 1). */
const witnessRows = (): number[][] => {
  let seed = 1;
  const random = (): number => (seed = (seed * 48271) % 2147483647) / 2147483647;
  return Array.from({ length: 40 }, (_, i) => {
    const a = (2 * Math.PI * (i + 0.3 * random())) / 40;
    return [round5(Math.cos(a)), round5(Math.sin(a))];
  });
};

/** The unit square, corners in cyclic order. */
const square: PointCloud = pointCloud([[0, 0], [1, 0], [1, 1], [0, 1]]);

export async function useRoot(expectedVersion: string): Promise<void> {
  await load();
  const loaded: boolean = isLoaded();
  expect(loaded, 'isLoaded() after load()');
  const v: string = version();
  expect(v === expectedVersion, `version() is ${v}`);

  // --- objects and typed arrays -------------------------------------------
  expect(square.d === 2 && square.coords instanceof Float64Array && square.coords.length === 8, 'pointCloud');
  const hollow: Simplex[] = [
    { vertices: [0], filtration: 0 },
    { vertices: [1], filtration: 0 },
    { vertices: [2], filtration: 0 },
    { vertices: [1, 0], filtration: 1 },
    { vertices: [1, 2], filtration: 1 },
    { vertices: [0, 2], filtration: 2 },
    { vertices: [0, 1, 2], filtration: 3 }
  ];
  const triangle: Complex = flatten(hollow);
  const scale: Scale = triangle.scale;
  expect(scale === 'value', 'flatten() defaults to the value scale');
  same(triangle.vertices, [0, 1, 2, 0, 1, 1, 2, 0, 2, 0, 1, 2], 'flatten() sorts each simplex');
  const back: Simplex[] = materialize(triangle);
  expect(back.length === 7 && back[3]?.vertices.join() === '0,1', 'materialize(complex)');

  // --- persistence of a complex -------------------------------------------
  const opts: PersistenceOptions = { coeff: 3 };
  const D: Diagram = persistence(triangle, opts);
  expect(D.coeff === 3 && D.scale === 'value', 'persistence() coeff and scale');
  const h0OfTriangle: number[] = Array.from(D.pairs[0] ?? []);
  same(h0OfTriangle.slice().sort((x, y) => x - y), [0, 0, 0, 1, 1, Infinity], 'H0 of the triangle: two merges at 1, one essential class');
  same(firstPair(D.pairs[1], 'H1 of the hollow triangle'), [2, 3], 'H1 of the triangle filled at 3');
  const loose: ComplexLike = { vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 0, 1] };
  same(persistence(loose).pairs[0] ?? [], [0, 1, 0, Infinity], 'persistence() of number arrays');

  // --- Rips ----------------------------------------------------------------
  const ripsOpts: RipsPersistenceOptions = { maxDim: 1, representatives: { kind: 'cycles', dims: [1] } };
  const R: RipsPersistence = ripsPersistence(square, ripsOpts);
  expect((R.pairs[0]?.length ?? 0) === 8, 'Rips H0 of the square: four classes');
  same(firstPair(R.pairs[1], 'Rips H1'), [1, Math.SQRT2], 'Rips H1 of the square');
  expect(R.representatives !== undefined, 'representatives requested');
  const reps: RipsRepresentative[] = materialize(R.representatives);
  const loop = reps.find((r) => r.dim === 1);
  expect(loop !== undefined && loop.birth === 1 && loop.death === Math.SQRT2, 'an H1 representative');
  same(loop.vertices, [0, 1, 2, 3], 'the H1 cycle runs through every corner');
  expect(loop.simplices.length === 4 && loop.simplices.every((e) => e.length === 2), 'the cycle is four edges');

  const distances: DistanceMatrix = {
    distances: Float64Array.from([0, 1, Math.SQRT2, 1, 1, 0, 1, Math.SQRT2, Math.SQRT2, 1, 0, 1, 1, Math.SQRT2, 1, 0])
  };
  const ripsComplexOpts: RipsComplexOptions = { maxEdgeLength: 1.2, maxSimplexDim: 2 };
  const sides: Complex = ripsComplex(distances, ripsComplexOpts);
  expect(sides.filtrations.length === 8 && sides.scale === 'edgeLength', 'Rips complex of a distance matrix: 4 vertices, 4 sides');
  const full: Complex = ripsComplex(square, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
  expect(full.filtrations.length === 14, 'full Rips complex of the square');
  same(firstPair(persistence(full).pairs[1], 'persistence of the Rips complex'), [1, Math.SQRT2], 'H1 via the complex');

  // --- Čech, Delaunay–Čech, alpha -----------------------------------------
  const half = Math.SQRT1_2;
  const cechOpts: CechComplexOptions = { maxRadius: Infinity, maxSimplexDim: 2 };
  const cech: Complex = cechComplex(square, cechOpts);
  expect(cech.scale === 'radius' && cech.filtrations.length === 14, 'Čech complex of the square');
  const C: BuilderPersistence = cechPersistence(square, { maxRadius: 2, maxSimplexDim: 2, complex: true });
  same(firstPair(C.pairs[1], 'Čech H1'), [0.5, half], 'Čech H1 of the square', 1e-12);
  expect(C.complex !== undefined && C.complex.scale === 'radius', 'cechPersistence({ complex: true })');
  const dc: ComplexWithOptionalProjection = delaunayCechComplex(square, { maxRadius: Infinity });
  expect(dc.projectionInfo === undefined, 'no flattening asked for');
  same(firstPair(persistence(dc).pairs[1], 'Delaunay–Čech H1'), [0.5, half], 'Delaunay–Čech H1', 1e-12);

  // Alpha is 3D: the regular tetrahedron's faces close a cavity at squared radius 8/3, filled at 3.
  const tetra: PointCloud = pointCloud([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]);
  const alphaOpts: AlphaComplexOptions = { weights: [0, 0, 0, 0] };
  const alpha: ComplexWithOptionalProjection = alphaComplex(tetra, alphaOpts);
  expect(alpha.scale === 'squaredRadius' && alpha.filtrations.length === 15, 'alpha complex of the tetrahedron');
  const A: AlphaPersistence = alphaPersistence(tetra, { complex: true, coeff: 2 });
  same(firstPair(A.pairs[2], 'alpha H2'), [8 / 3, 3], 'alpha H2 of the tetrahedron', 1e-12);
  const alphaFromPersistence: ComplexWithOptionalProjection | undefined = A.complex;
  expect(alphaFromPersistence?.filtrations.length === alpha.filtrations.length, 'alphaPersistence({ complex: true })');

  const colors = [0, 0, 0, 1];
  const coupledOpts: CoupledAlphaComplexOptions = { colors, maxSimplexDim: 2 };
  const upper: Complex = coupledAlphaComplex(pointCloud([[-1, 0], [1, 0], [0, 1.5], [0, 0.4]]), coupledOpts);
  const lower: Simplex[] = materialize(upper).filter((s) => s.vertices.every((x) => colors[x] === 0));
  expect(upper.filtrations.length === 14 && lower.length === 7, 'coupled alpha: 14 and 7 simplices');
  same(persistence(flatten(lower, 'squaredRadius')).pairs[1] ?? [], [1, 1.1736111111111112], 'subsetX H1');
  same(persistence(upper).pairs[1] ?? [], [], 'the whole coupled complex has no H1');

  const layerOpts: ChromaticAlphaComplexOptions = { colors: [0, 0, 1, 2] };
  const chromatic: Complex = chromaticAlphaComplex(tetra, layerOpts);
  const prefixOptions: ChromaticAlphaLayersOptions = { ...layerOpts, layers: 3 };
  const layers: ChromaticAlphaLayers = chromaticAlphaComplex(tetra, prefixOptions);
  const firstTwo: Uint32Array = chromaticSubcomplexIndices(chromatic, layerOpts.colors, [0, 1]);
  same(firstTwo, Array.from(layers.rows[1]!), 'the second layer equals the induced two-colour subcomplex');
  same(layers.rows.map((row) => row.length), [3, 7, 15], 'nested subcomplexes of a tetrahedron');

  // --- witness, order-k Delaunay mosaic ----------------------------------------------
  const witnessOpts: WitnessComplexOptions = { numLandmarks: 10, maxAlphaSquare: 2, maxSimplexDim: 2 };
  const witness: Complex = witnessComplex(pointCloud(witnessRows()), witnessOpts);
  expect(witness.filtrations.length === 127, `witness complex: ${witness.filtrations.length} simplices`);
  same(persistence(witness).pairs[1] ?? [], [0, 1.9171547161999998], 'witness H1');

  let seed = 1;
  const random = (): number => (seed = (seed * 48271) % 2147483647) / 2147483647;
  const cube: PointCloud = pointCloud(Array.from({ length: 30 }, () => [random(), random(), random()]));
  const cover: OrderKDelaunayMosaic = orderKDelaunayMosaic(cube, { k: 2 });
  expect(cover.mosaicVertices.length === 158 && cover.filtrations.length === 3439, 'order-k Delaunay mosaic size');
  same(cover.mosaicVertices[0] ?? [], [0, 3], 'mosaic vertex 0');
  expect(cover.diagnostics.incompleteRhomboidIntervals === 0, 'k-fold diagnostics');
  const K: BuilderPersistence<OrderKDelaunayMosaic> = orderKDelaunayMosaicPersistence(cube, { k: 2, coeff: 3 });
  same(K.pairs.map((p) => p.length / 2), [65, 98, 38, 0], 'order-k Delaunay mosaic pairs per dimension');

  // --- ellipsoids ----------------------------------------------------------
  const ellipse: PointCloud = pointCloud(ellipseRows);
  const ellipsoidOpts: RipsTypeEllipsoidComplexOptions = { neighbors: 4, axes: 2, maxSimplexDim: 2 };
  expect(ripsTypeEllipsoidComplex(ellipse, ellipsoidOpts).filtrations.length === 298, 'ellipsoid Rips complex size');
  const ER: BuilderPersistence = ripsTypeEllipsoidPersistence(ellipse, ellipsoidOpts);
  same(ER.pairs[1] ?? [], [1.3574889277338271, 3.668906486762351], 'ellipsoid Rips H1');
  const fitted: EllipsoidGeometry[] = ellipsoids(ellipse, { neighbors: 4, axes: 2 });
  const first = fitted[0];
  expect(first !== undefined, 'one ellipsoid per point');
  same(first.center, [2, 0], 'first ellipsoid centre', 1e-12);
  same(first.semiAxes, [1, 0.5], 'first ellipsoid semi-axes', 1e-12);
  const nerveOpts: EllipsoidalCechPersistenceOptions = { neighbors: 4, axes: 2, maxSimplexDim: 2, maxRadius: 3 };
  expect(ellipsoidalCechComplex(ellipse, nerveOpts).filtrations.length === 235, 'ellipsoid Čech complex size');
  const nerve: BuilderPersistence = ellipsoidalCechPersistence(ellipse, nerveOpts);
  expect((nerve.pairs[1]?.length ?? 0) / 2 === 2 && nerve.scale === 'radius', 'ellipsoid Čech H1 count');

  // --- wings ---------------------------------------------------------------
  const wingOpts: WingPersistenceOptions = { q: 1 / 3, theta: Math.PI / 2, normals: 6, maxSimplexDim: 2 };
  const W: BuilderPersistence = wingPersistence(ellipse, wingOpts);
  same(W.pairs[1] ?? [], [0.6453742279525182, 1.8232000035322347], 'wing H1');
  const w: WingGeometry[] = wings(ellipse, { q: 1 / 3, theta: Math.PI / 2, normals: 6 });
  const source: WingNormalSource | undefined = w[0]?.normalSource;
  expect(source === 'osculating', `first wing normal source ${String(source)}`);
  const a: Complex = wingComplex(ellipse, wingOpts);
  const b: Complex = wingComplex(ellipse, { ...wingOpts, normals: w.flatMap((x) => x.normal) });
  expect(a.filtrations.every((f, i) => Object.is(f, b.filtrations[i])), 'wings() normals reproduce the complex');

  // --- box filtration ------------------------------------------------------
  const boxOpts: BoxFiltrationOptions = { stepSize: 0.1, weight: 0.5, maxSimplexDim: 2 };
  const ring: PointCloud = pointCloud(circle(12));
  const box: BoxFiltration = boxFiltration(ring, boxOpts);
  expect(box.numSteps === 19 && box.numEdges === 66 && box.diagnostics.iterationCapHits === 0, 'box filtration');
  const B: BuilderPersistence<BoxFiltration> = boxFiltrationPersistence(ring, boxOpts);
  same(B.pairs[1] ?? [], [0.9, 1.4000000000000001], 'box filtration H1');

  // --- cubical -------------------------------------------------------------
  const image: Grid = {
    values: Float64Array.from([
      100, 100, 100, 100, 100,
      100, 0, 0, 0, 100,
      100, 0, 100, 0, 100,
      100, 0, 0, 0, 100,
      100, 100, 100, 100, 100
    ]),
    shape: [5, 5]
  };
  const cells: CubicalComplex = cubicalComplex(image);
  expect(cells.cells.length === 121 && cells.dims.length === 121 && cells.scale === 'value', 'cubical complex of a 5×5 image');
  same(cubicalPersistence(image).pairs[1] ?? [], [0, 100], 'cubical H1 (T-construction)');
  const vOpts: CubicalPersistenceOptions = { construction: 'V' };
  same(cubicalPersistence({ values: Float64Array.from([0, 0, 0, 0, 5, 0, 0, 0, 0]), shape: [3, 3] }, vOpts).pairs[1] ?? [], [0, 5], 'cubical H1 (V-construction)');

  // --- zigzag --------------------------------------------------------------
  // Two vertices joined by an edge that is then removed: the second
  // component dies when the edge comes in and is born again when it goes.
  const ops: ZigzagOp[] = [insertOp(0, [], 0, 0), insertOp(1, [], 0, 1), insertOp(2, [0, 1], 1, 2), removeOp(2, 3)];
  const edge: InsertOp = ops[2] as InsertOp;
  const removal: RemoveOp = removeOp(2);
  expect(edge.type === 'insert' && removal.type === 'remove' && removal.value === undefined, 'insertOp / removeOp');
  const Z: ZigzagPersistence = zigzagPersistence(ops);
  expect(Z.coeff === 2 && Z.scale === 'value' && Z.pairs !== undefined, 'zigzag on values');
  const h0 = Array.from(Z.pairs[0] ?? []);
  const bars = [0, 2, 4].filter((i) => i < h0.length).map((i) => `${h0[i]}-${h0[i + 1]}`).sort();
  expect(bars.join() === ['0-Infinity', '1-2', '3-Infinity'].sort().join(), `zigzag H0 bars ${bars.join()}`);

  // --- vineyard ------------------------------------------------------------
  // Two vertices that exchange their values under an edge: one transposition,
  // which switches the pairing; each of the two vines gets a breakpoint at 1/2.
  const frames: Vec[] = [[1, 0, 2]];
  const repOpts: VineyardRepresentativesOptions = { times: [0, 0.5, 1], dims: [0] };
  const vineyardOptions: VineyardOptions = { minPersistence: 0, coeff: 2, representatives: repOpts };
  const vines: Vineyard = vineyard({ vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 1, 2] }, frames, vineyardOptions);
  const vineReps: VineyardRepresentatives | undefined = vines.representatives;
  expect(vineReps !== undefined && vineReps.times.length === 6 && vineReps.coefficients.every((c) => c === 1), 'vineyard representatives');
  expect(vines.coeff === 2 && vines.transpositions === 1 && vines.switches === 1, 'vineyard counts');
  same(vines.offsets, [0, 3, 6], 'vineyard offsets');
  same(vines.times, [0, 0.5, 1, 0, 0.5, 1], 'vineyard breakpoint times');
  same(vines.births, [1, 0.5, 1, 0, 0.5, 0], 'vineyard births');
  same(vines.birthSimplices, [1, 0, 0, 0, 1, 1], 'vineyard birth simplices');
  same(vines.deathSimplices, [2, 2, 2, -1, -1, -1], 'vineyard death simplices');
  // Three pixels whose ends exchange their values; a square stretched to a rectangle.
  const cubicalVines: CubicalVineyard = cubicalVineyard([
    { shape: [3], values: Float64Array.of(0, 5, 1) },
    { shape: [3], values: Float64Array.of(1, 5, 0) }
  ]);
  same(cubicalVines.birthCells.subarray(0, 3), [4, 0, 0], 'cubical vineyard birth cells');
  expect(cubicalVines.shape.join() === '3' && cubicalVines.scale === 'value', 'cubical vineyard shape');
  const ripsVineyardOptions: RipsVineyardOptions = { maxDim: 1, maxEdgeLength: Infinity };
  const ripsVines: RipsVineyard = ripsVineyard([
    { coords: Float64Array.of(0, 0, 1, 0, 0.9, 1, -0.2, 1), d: 2 },
    { coords: Float64Array.of(0, 0, 2, 0, 1.9, 1, -0.2, 1), d: 2 }
  ], ripsVineyardOptions);
  same(ripsVines.dims, [0, 0, 0, 0, 1], 'rips vineyard dims');
  expect(ripsVines.complex.filtrations.length === 14 && ripsVines.complex.scale === 'edgeLength', 'rips vineyard complex');

  // --- volume-optimal cycles ----------------------------------------------
  const cycles: VolumeOptimalCycles = volumeOptimalCycles(alphaComplex(tetra), { dim: 2 });
  same(cycles.births, [2.6666666666666665], 'volume-optimal birth');
  same(cycles.deaths, [3], 'volume-optimal death');
  const shells: VolumeOptimalCycle[] = materialize(cycles);
  expect(shells[0]?.found === true && shells[0].volumeSimplices.length === 1, 'materialize(cycles)');
  const one: VolumeOptimalCycles = volumeOptimalCycles(alphaComplex(tetra), { dim: 2, pair: [cycles.births[0]!, 3] });
  same(one.volumeVertices, [0, 1, 2, 3], 'one pair');

  // --- reading diagrams ----------------------------------------------------
  // The README's octagon: cos(π/4) = √½ is the constant Math.SQRT1_2.
  const s = Math.SQRT1_2;
  const octagon: RipsPersistence = ripsPersistence(pointCloud([[1, 0], [s, s], [0, 1], [-s, s], [-1, 0], [-s, -s], [0, -1], [s, -s]]));
  same(bettiNumbers(octagon, 1), [1, 1], 'Betti numbers of the octagon at 1');
  const curves: Uint32Array[] = bettiCurve(octagon, [0, 0.5, 1, 1.5, 2]);
  same(curves[0] ?? [], [8, 8, 1, 1, 1], 'Betti curve H0');
  same(curves[1] ?? [], [0, 0, 1, 1, 0], 'Betti curve H1');

  const nested: Vec = [0, 4, 1, 3];
  const landscapeOpts: PersistenceLandscapeOptions = { grid: [0, 1, 2, 3, 4], layers: 2 };
  const [lambda1, lambda2] = persistenceLandscape(nested, landscapeOpts);
  same(lambda1 ?? [], [0, 1, 2, 1, 0], 'λ1');
  same(lambda2 ?? [], [0, 0, 1, 0, 0], 'λ2');
  const imageOpts: PersistenceImageOptions = { resolution: [20, 20] };
  const pi: PersistenceImage = persistenceImage(Float64Array.from(nested), imageOpts);
  const bounds: ImageBounds = pi.bounds;
  expect(pi.shape[0] === 20 && pi.shape[1] === 20 && pi.values.length === 400, 'persistence image shape');
  same([bounds.birthMin, bounds.birthMax, bounds.persMin, bounds.persMax], [-0.1, 1.1, 0, 4.4], 'image bounds', 1e-12);
  // A persistence image is an image: it goes straight into cubicalPersistence.
  const imageDiagram: Diagram = cubicalPersistence({ values: pi.values, shape: [...pi.shape] });
  expect(imageDiagram.pairs.length >= 1, 'cubical persistence of a persistence image');

  const bottleneck: DiagramMatching = diagramBottleneck([0, 2, 1, 3], [0, 2.5]);
  expect(bottleneck.distance === 1, 'bottleneck distance');
  same(bottleneck.matching, [0, -1, 1, 0], 'bottleneck matching');
  const wOpts: DiagramWassersteinOptions = { order: 2 };
  const w2: DiagramMatching = diagramWasserstein([0, 2, 1, 3], [0, 2.5], wOpts);
  expect(w2.distance === 1.118033988749895, `W2 distance ${w2.distance}`);
  same(w2.matching, [0, 0, 1, -1], 'W2 matching');
}
