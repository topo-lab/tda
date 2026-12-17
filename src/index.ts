/**
 * `@topolab/tda`: topolab TDA, topological data analysis in Rust compiled
 * to WebAssembly. Call {@link load} once; the functions are then plain calls.
 *
 * Point clouds are `{ coords, d }` (row-major `Float64Array`, `d`
 * coordinates per point; {@link pointCloud} converts rows), images and
 * volumes `{ values, shape }` in NumPy's order. Complexes come back as typed
 * arrays (`{ vertices, offsets, filtrations, scale }`) and diagrams as one
 * `[birth, death, …]` array per homology dimension (`{ pairs, scale, coeff }`).
 * Results are plain objects of typed arrays, numbers, strings and booleans,
 * so they survive `postMessage` and `structuredClone` whole. A bad argument
 * throws a `TypeError` (wrong type, or an option the function does not
 * take) or a `RangeError` (out of range) whose message names the parameter;
 * an input over a size limit throws a `RangeError`, and a failure inside an
 * engine an `Error` with the engine's message.
 *
 * Functions are named for what they return: `xComplex` a filtered complex,
 * `xPersistence` a persistence diagram, `diagramX` a distance between two
 * diagrams; variants are options.
 *
 * @packageDocumentation
 */

export { load, unload, isLoaded, version } from './load.js';
export type { LoadSource } from './load.js';
export type { PointCloud, Vec } from './check.js';
export type {
  Complex,
  ComplexLike,
  CubicalComplex,
  Diagram,
  DistanceMatrix,
  Grid,
  BuilderPersistence,
  BuilderPersistenceOptions,
  Scale,
  Simplex
} from './types.js';

export {
  ripsComplex,
  cechComplex,
  cechPersistence,
  delaunayCechComplex,
  alphaComplex,
  alphaPersistence,
  chromaticAlphaComplex,
  chromaticSubcomplexIndices,
  coupledAlphaComplex,
  witnessComplex,
  orderKDelaunayMosaic,
  orderKDelaunayMosaicPersistence,
  ellipsoids,
  ripsTypeEllipsoidComplex,
  ripsTypeEllipsoidPersistence,
  ellipsoidalCechComplex,
  ellipsoidalCechPersistence,
  wings,
  wingComplex,
  wingPersistence,
  boxFiltration,
  boxFiltrationPersistence,
  cubicalComplex
} from './complex.js';
export type {
  RipsComplexOptions,
  CechComplexOptions,
  CechPersistenceOptions,
  DelaunayCechComplexOptions,
  AlphaComplexOptions,
  AlphaPersistenceOptions,
  AlphaPersistence,
  ProjectionInfo,
  ComplexWithOptionalProjection,
  CoupledAlphaComplexOptions,
  ChromaticAlphaComplexOptions,
  ChromaticAlphaLayersOptions,
  ChromaticAlphaLayers,
  WitnessComplexOptions,
  OrderKDelaunayMosaic,
  OrderKDelaunayMosaicOptions,
  OrderKDelaunayMosaicDiagnostics,
  OrderKDelaunayMosaicPersistenceOptions,
  EllipsoidAxes,
  EllipsoidGeometry,
  EllipsoidOptions,
  RipsTypeEllipsoidComplexOptions,
  RipsTypeEllipsoidPersistenceOptions,
  EllipsoidalCechComplexOptions,
  EllipsoidalCechPersistenceOptions,
  WingGeometry,
  WingNormalSource,
  WingOptions,
  WingComplexOptions,
  WingPersistenceOptions,
  BoxExtent,
  BoxFiltration,
  BoxFiltrationDiagnostics,
  BoxFiltrationOptions,
  BoxFiltrationPersistenceOptions
} from './complex.js';

export {
  functionRipsPresentation,
  degreeRipsPresentation,
  bifiltrationPresentation,
  bigradedBetti,
  barcode,
  coarsenPresentation,
  firepPresentation
} from './two_parameter.js';
export { parseRivetInput, rivetPresentation } from './rivet_input.js';
export type { RivetInput, RivetPresentationOptions } from './rivet_input.js';
export type {
  Presentation,
  FunctionRipsPresentationOptions,
  DegreeRipsPresentationOptions,
  Bifiltration,
  BifiltrationPresentationOptions,
  BigradedBetti,
  SliceLine,
  Barcode,
  CoarsenPresentationOptions,
  Firep,
  FirepMatrix,
  FirepPresentationOptions
} from './two_parameter.js';

export {
  persistence,
  ripsPersistence,
  cubicalPersistence,
  zigzagPersistence,
  insertOp,
  removeOp,
  volumeOptimalCycles
} from './persistence.js';
export type {
  PersistenceOptions,
  RipsPersistence,
  RipsPersistenceOptions,
  RipsRepresentatives,
  RepresentativesOptions,
  CubicalPersistenceOptions,
  InsertOp,
  RemoveOp,
  ZigzagOp,
  PackedZigzag,
  ZigzagPersistence,
  ZigzagPersistenceOptions,
  VolumeOptimalCycles,
  VolumeOptimalCyclesOptions
} from './persistence.js';

export { cubicalVineyard, ripsVineyard, vineyard } from './vineyard.js';
export type {
  CubicalVineyard,
  RipsVineyard,
  RipsVineyardOptions,
  Vineyard,
  VineyardOptions,
  VineyardRepresentatives,
  VineyardRepresentativesOptions
} from './vineyard.js';

export {
  bettiNumbers,
  bettiCurve,
  persistenceLandscape,
  persistenceImage,
  diagramWasserstein,
  diagramBottleneck
} from './diagram.js';
export type {
  PersistenceLandscapeOptions,
  ImageBounds,
  PersistenceImage,
  PersistenceImageOptions,
  DiagramWassersteinOptions,
  DiagramMatching
} from './diagram.js';

export { pointCloud, materialize, flatten } from './flat.js';
export type { RipsRepresentative, VolumeOptimalCycle } from './flat.js';

export type { CapacityError, CapacityDetails } from './memory.js';
