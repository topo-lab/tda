/**
 * The package's surface, pinned (API review rows u2–u4): which entry points
 * exist, what each exports at run time and in its type declarations, that
 * the built files are private, and that the README's API reference lists
 * exactly those exports. The package imports itself by name, so the
 * "exports" map of package.json is what resolves.
 *
 * FAILURE LIST, written before the tests:
 *  E1 an entry point added, removed or renamed, or ./dist/* exported again
 *  E2 an export added or removed without a decision (a helper, an internal
 *     check, a raw-module type, a 0.2 name kept as an alias)
 *  E3 a value exported only as a type or the other way round
 *  E4 a built file importable by path (dist/pkg/tda_wasm.js, dist/load.js, …), or a
 *     binary not at its documented path
 *  E5 the README lists another set of exports than the code
 *  E6 the package name, version or "private" flag wrong (rows s1, p3, p5)
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import ts from 'typescript';

const PKG = fileURLToPath(new URL('..', import.meta.url));
const manifest = JSON.parse(readFileSync(`${PKG}package.json`, 'utf8'));

const ROOT_VALUES = [
  'alphaComplex', 'alphaPersistence', 'bettiCurve', 'bettiNumbers', 'boxFiltration', 'boxFiltrationPersistence',
  'cechComplex', 'cechPersistence', 'coupledAlphaComplex', 'cubicalComplex', 'cubicalPersistence', 'delaunayCechComplex',
  'diagramBottleneck', 'diagramWasserstein', 'ellipsoidCechComplex', 'ellipsoidCechPersistence', 'ellipsoidRipsComplex',
  'ellipsoidRipsPersistence', 'ellipsoids', 'flatten', 'insertOp', 'isLoaded', 'kFoldCoverComplex', 'kFoldCoverPersistence',
  'load', 'materialize', 'persistence', 'persistenceImage', 'persistenceLandscape', 'pointCloud', 'removeOp', 'ripsComplex',
  'ripsPersistence', 'unload', 'version', 'volumeOptimalCycles', 'wingComplex', 'wingPersistence', 'wings', 'witnessComplex',
  'zigzagPersistence'
];
const ROOT_TYPES = [
  'AlphaComplexOptions', 'AlphaPersistence', 'AlphaPersistenceOptions', 'BoxExtent', 'BoxFiltration', 'BoxFiltrationDiagnostics',
  'BoxFiltrationOptions', 'BoxFiltrationPersistenceOptions', 'BuilderPersistence', 'BuilderPersistenceOptions', 'CapacityDetails', 'CapacityError',
  'CechComplexOptions', 'CechPersistenceOptions', 'Complex', 'ComplexLike', 'CoupledAlphaComplexOptions', 'CubicalComplex',
  'CubicalPersistenceOptions', 'DelaunayCechComplexOptions', 'Diagram', 'DiagramMatching', 'DiagramWassersteinOptions',
  'DistanceMatrix', 'EllipsoidAxes', 'EllipsoidCechComplexOptions', 'EllipsoidCechPersistenceOptions', 'EllipsoidGeometry',
  'EllipsoidOptions', 'EllipsoidRipsComplexOptions', 'EllipsoidRipsPersistenceOptions', 'FlattenableComplex', 'Flattened', 'Grid', 'ImageBounds', 'InsertOp',
  'KFoldCoverComplex', 'KFoldCoverComplexOptions', 'KFoldCoverDiagnostics', 'KFoldCoverPersistenceOptions', 'LoadSource',
  'PackedZigzag', 'PersistenceImage', 'PersistenceImageOptions', 'PersistenceLandscapeOptions', 'PersistenceOptions', 'PointCloud',
  'RemoveOp', 'RepresentativesOptions', 'RipsComplexOptions', 'RipsPersistence', 'RipsPersistenceOptions',
  'RipsRepresentative', 'RipsRepresentatives', 'Scale', 'Simplex', 'Vec', 'VolumeOptimalCycle', 'VolumeOptimalCycles',
  'VolumeOptimalCyclesOptions', 'WingComplexOptions', 'WingGeometry', 'WingNormalSource', 'WingOptions',
  'WingPersistenceOptions', 'WitnessComplexOptions', 'ZigzagOp', 'ZigzagPersistence', 'ZigzagPersistenceOptions'
];
const LADDER_VALUES = [
  'cl4Catalogue', 'clnCatalogue', 'connectedPersistenceDiagram', 'courseRank', 'decomposeCL4', 'flattenLadderFiltration',
  'intervalApproximation', 'intervalName', 'isLoaded', 'load', 'ripsThinningLadder', 'unload', 'version'
];
const LADDER_TYPES = [
  'CL4Course', 'CL4Decomposition', 'CL4Indecomposable', 'CLnIndecomposable', 'CpdCouplingV1', 'CpdPointV1', 'CpdRecordMeta',
  'CpdRecordV1', 'FlatLadderFiltration', 'IntervalApproximation', 'LadderFiltration', 'LadderInterval', 'LadderOptions',
  'LoadSource', 'PointCloud', 'RipsThinningOptions'
];
const MAPPER_VALUES = ['MAPPER_SCHEMA_ID', 'load', 'mapper'];
const EXPERIMENTAL_VALUES = ['prepareComplex'];
const EXPERIMENTAL_TYPES = ['PreparedComplex'];
const MAPPER_TYPES = [
  'MapperCluster', 'MapperClusterOptions', 'MapperCoordinateFilter', 'MapperCover', 'MapperCoverOptions', 'MapperCoverSet',
  'MapperEdge', 'MapperFilterOptions', 'MapperLens', 'MapperNerveSummary', 'MapperNode', 'MapperOptions', 'MapperProvenance',
  'MapperProvenanceOptions', 'MapperRecordV1', 'MapperSchemaId', 'MapperThresholdComponentsCluster', 'MapperUserFilter',
  'PointCloud'
];

/** Every name a declaration file exports (values and types), via the TypeScript checker. */
function declared(file) {
  const program = ts.createProgram([file], { lib: ['lib.es2022.d.ts', 'lib.dom.d.ts'], skipLibCheck: true });
  const checker = program.getTypeChecker();
  const source = program.getSourceFile(file);
  return checker.getExportsOfModule(checker.getSymbolAtLocation(source)).map((s) => s.name).sort();
}

const sorted = (list) => [...list].sort();

test('package.json: @topolab/tda-wasm 0.3.0, private, exports ., ./mapper, ./ladder, ./experimental, the two binaries and ./package.json', () => {
  assert.equal(manifest.name, '@topolab/tda-wasm');
  assert.equal(manifest.version, '0.3.0');
  assert.equal(manifest.private, true);
  assert.deepEqual(Object.keys(manifest.exports).sort(), ['.', './experimental', './ladder', './ladder.wasm', './mapper', './package.json', './tda.wasm']);
  assert.equal(manifest.exports['./tda.wasm'], './dist/tda.wasm');
  assert.equal(manifest.exports['./ladder.wasm'], './dist/ladder/tda_ladder_bg.wasm');
});

test('the root exports the documented values, and its declarations the documented types', async () => {
  const root = await import('@topolab/tda-wasm');
  assert.deepEqual(Object.keys(root).sort(), sorted(ROOT_VALUES));
  for (const name of ROOT_VALUES) assert.equal(typeof root[name], 'function', name);
  assert.deepEqual(declared(`${PKG}dist/index.d.ts`), sorted([...ROOT_VALUES, ...ROOT_TYPES]));
});

test('./ladder exports the documented values and types', async () => {
  const ladder = await import('@topolab/tda-wasm/ladder');
  assert.deepEqual(Object.keys(ladder).sort(), sorted(LADDER_VALUES));
  assert.deepEqual(declared(`${PKG}dist/ladder.d.ts`), sorted([...LADDER_VALUES, ...LADDER_TYPES]));
});

test('./mapper exports mapper, load, MAPPER_SCHEMA_ID and the record types, nothing else', async () => {
  const mapper = await import('@topolab/tda-wasm/mapper');
  assert.deepEqual(Object.keys(mapper).sort(), sorted(MAPPER_VALUES));
  assert.equal(mapper.load, (await import('@topolab/tda-wasm')).load, './mapper loads the root module');
  assert.equal(mapper.MAPPER_SCHEMA_ID, 'topolab.mapper.v1');
  assert.deepEqual(declared(`${PKG}dist/mapper/index.d.ts`), sorted([...MAPPER_VALUES, ...MAPPER_TYPES]));
});

test('./experimental exports prepareComplex and its handle type only; the root does not', async () => {
  const experimental = await import('@topolab/tda-wasm/experimental');
  assert.deepEqual(Object.keys(experimental).sort(), sorted(EXPERIMENTAL_VALUES));
  assert.equal(typeof experimental.prepareComplex, 'function');
  assert.deepEqual(declared(`${PKG}dist/experimental.d.ts`), sorted([...EXPERIMENTAL_VALUES, ...EXPERIMENTAL_TYPES]));
  const root = await import('@topolab/tda-wasm');
  for (const name of [...EXPERIMENTAL_VALUES, ...EXPERIMENTAL_TYPES]) assert.equal(name in root, false, name);
  assert.equal(declared(`${PKG}dist/index.d.ts`).includes('PreparedComplex'), false);
});

test('no 0.2 name survives as an alias', async () => {
  const root = await import('@topolab/tda-wasm');
  for (const old of [
    'GudhiPersistentCohomology', 'GudhiAlphaComplex', 'getDefaultInstance', 'computeMapper', 'ComplexHandle',
    'createInsertOp', 'createRemoveOp', 'lifetime', 'flatComplexStats', 'simplexVertices', 'handleFinalizerStats'
  ]) {
    assert.equal(old in root, false, old);
  }
  const ladder = await import('@topolab/tda-wasm/ladder');
  for (const old of ['initLadder', 'ladderVersion', 'ladderIntervalName']) assert.equal(old in ladder, false, old);
});

test('the binaries resolve at @topolab/tda-wasm/tda.wasm and /ladder.wasm; built files are private', () => {
  assert.equal(fileURLToPath(import.meta.resolve('@topolab/tda-wasm/tda.wasm')), `${PKG}dist/tda.wasm`);
  assert.equal(fileURLToPath(import.meta.resolve('@topolab/tda-wasm/ladder.wasm')), `${PKG}dist/ladder/tda_ladder_bg.wasm`);
  assert.equal(fileURLToPath(import.meta.resolve('@topolab/tda-wasm/package.json')), `${PKG}package.json`);
  for (const path of [
    'dist/index.js', 'dist/prepared.js', 'dist/experimental.js', 'dist/pkg/tda_wasm.js', 'dist/tda.wasm', 'dist/load.js', 'dist/ladder/tda_ladder.js', 'persistent_cohomology',
    'persistent_cohomology_types', 'types', 'dist/persistent_cohomology.wasm', 'src/index.ts'
  ]) {
    assert.throws(() => import.meta.resolve(`@topolab/tda-wasm/${path}`), { code: 'ERR_PACKAGE_PATH_NOT_EXPORTED' }, path);
  }
});

test("the README's API reference lists every export of each entry point, and nothing else", () => {
  const readme = readFileSync(`${PKG}README.md`, 'utf8');
  const section = (specifier) => {
    const start = readme.indexOf(`\n### \`${specifier}\`\n`);
    assert.ok(start >= 0, `README has no "### \`${specifier}\`" section`);
    const end = readme.indexOf('\n### ', start + 1);
    const body = readme.slice(start, end < 0 ? undefined : end);
    // the names in the first column of the section's export table
    return [...body.matchAll(/^\| `([A-Za-z0-9_]+)` \|/gm)].map((m) => m[1]).sort();
  };
  assert.deepEqual(section('@topolab/tda-wasm'), sorted([...ROOT_VALUES, ...ROOT_TYPES]));
  assert.deepEqual(section('@topolab/tda-wasm/ladder'), sorted([...LADDER_VALUES, ...LADDER_TYPES]));
  assert.deepEqual(section('@topolab/tda-wasm/mapper'), sorted([...MAPPER_VALUES, ...MAPPER_TYPES]));
  assert.deepEqual(section('@topolab/tda-wasm/experimental'), sorted([...EXPERIMENTAL_VALUES, ...EXPERIMENTAL_TYPES]));
});

test('version() of both modules is the package version', async () => {
  const tda = await import('@topolab/tda-wasm');
  await tda.load();
  assert.equal(tda.version(), manifest.version);
  const ladder = await import('@topolab/tda-wasm/ladder');
  await ladder.load();
  assert.equal(ladder.version(), manifest.version);
});
