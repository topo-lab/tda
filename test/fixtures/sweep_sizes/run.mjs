// The calls of the size-sweep oracle and how their results are summarized,
// shared by record.mjs (on the recorded build) and test/sweep_sizes.test.mjs
// (on the build under test).
import { complexDigest, setDigest, countsByDimension } from '../flat_api/digest.mjs';
import { diagramSummary, errorMessage } from '../engine_routing/digest.mjs';

/** A complex as the oracle keeps it: order and set digests, counts per dimension. */
export function complexSummary(flat) {
  return {
    count: flat.filtrations.length,
    ordered: complexDigest(flat),
    set: setDigest(flat),
    byDim: countsByDimension(flat),
  };
}

const diagram = (pairs) => diagramSummary(pairs, { full: pairs.length <= 3 * 30 });

/** { error } or { value } of a call. */
function attempt(module, run) {
  let value;
  const error = errorMessage(module, () => {
    value = run();
  });
  return error === null ? { value } : { error };
}

/** A handle's numSimplices, simplices() and persistence(2) and (3); disposed. */
function handleSummary(h) {
  try {
    return {
      numSimplices: h.numSimplices,
      simplices: complexSummary(h.simplices()),
      persistence: diagram(h.persistence(2)),
      persistence3: diagram(h.persistence(3)),
    };
  } finally {
    h.dispose();
  }
}

function pipelineSummary(r) {
  const out = { pairs: diagram(r.pairs) };
  if (r.complex) out.complex = complexSummary(r.complex);
  return out;
}

const one = (module, run, shape) => {
  const r = attempt(module, run);
  return r.error !== undefined ? { error: r.error } : shape(r.value);
};

export function runAlpha(g, c) {
  const pts = Float64Array.from(c.points);
  return {
    complex: one(g.module, () => g.computeWeightedAlphaComplex(pts), complexSummary),
    pipeline: one(g.module, () => g.computeWeightedAlphaPipeline(pts, undefined, 2), pipelineSummary),
    pipelineWithSimplices: one(g.module, () => g.computeWeightedAlphaPipeline(pts, undefined, 2, { withSimplices: true }), pipelineSummary),
    pipelineZ3: one(g.module, () => g.computeWeightedAlphaPipeline(pts, undefined, 3), pipelineSummary),
    cutoff: one(g.module, () => g.computeWeightedAlphaComplex(pts, 0.05), complexSummary),
    handle: one(g.module, () => g.buildWeightedAlphaComplexHandle(pts), handleSummary),
  };
}

export function runDelaunayCech(g, c) {
  const pts = Float64Array.from(c.points);
  const cap = c.maxSimplexDim ?? 3;
  const r = c.maxRadius;
  return {
    complex: one(g.module, () => g.computeDelaunayCechComplex(pts, c.dimension, r, cap), complexSummary),
    pipeline: one(g.module, () => g.computeDelaunayCechPipeline(pts, c.dimension, r, cap, 2), pipelineSummary),
    pipelineWithSimplices: one(g.module, () => g.computeDelaunayCechPipeline(pts, c.dimension, r, cap, 2, { withSimplices: true }), pipelineSummary),
    handle: one(g.module, () => g.buildDelaunayCechComplexHandle(pts, c.dimension, r, cap), handleSummary),
    cechHandle: one(g.module, () => g.buildCechComplexHandle(pts, c.dimension, r, cap), handleSummary),
    cechPipeline: one(g.module, () => g.computeCechPipeline(pts, c.dimension, r, cap, 2), pipelineSummary),
  };
}
