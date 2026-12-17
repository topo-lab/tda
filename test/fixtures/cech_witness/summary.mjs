// What the Čech / witness port oracle records about one build, shared by the
// recorder (record.mjs) and the test (test/cech_witness.test.mjs) so both
// reduce a result to the same plain data.
//
// A complex: its size, its per-dimension counts and the digest of its flat
// arrays as the API returns them (../alpha_oracle/digest.mjs: offsets, vertex
// ids and every value bit, NaN canonical); for the cases marked `full` with
// at most FULL_LIMIT simplices, also every simplex with the 16 hex digits of
// its value (the digest covers the larger ones bit for bit). A diagram: the pairs of each
// dimension as hex bits, in the order the API returns them. A refusal: the
// error's class and its message.
import { complexDigest, dimensionCounts, hexBits } from '../alpha_oracle/digest.mjs';
import {
  cechCases, cechErrorCases, rawErrorCases, rawCases, cechPersistenceCases, delaunayCechCases, alphaCases,
  kFoldCases, witnessCases,
} from './inputs.mjs';

const FULL_LIMIT = 600;
const cloud = (points, d) => ({ coords: Float64Array.from(points), d });

function complexSummary(c, full) {
  const out = {
    count: c.filtrations.length,
    counts: dimensionCounts(c),
    digest: complexDigest(c),
  };
  if (full && c.filtrations.length <= FULL_LIMIT) {
    const bits = hexBits(c.filtrations);
    out.simplices = [];
    for (let i = 0; i < c.filtrations.length; i++) {
      out.simplices.push([Array.from(c.vertices.subarray(c.offsets[i], c.offsets[i + 1])), bits[i]]);
    }
  }
  return out;
}

function diagramSummary(D) {
  return { coeff: D.coeff, scale: D.scale, pairs: D.pairs.map((p) => hexBits(p)) };
}

function refusal(run) {
  try {
    run();
  } catch (error) {
    return { type: error?.constructor?.name ?? typeof error, message: error?.message ?? String(error) };
  }
  return null;
}

function attempt(run, summarizeResult) {
  try {
    return summarizeResult(run());
  } catch (error) {
    return { error: { type: error?.constructor?.name ?? typeof error, message: error?.message ?? String(error) } };
  }
}

export function summarize(tda, call) {
  const out = { cech: {}, cechErrors: {}, raw: {}, rawErrors: {}, cechPersistence: {}, delaunayCech: {}, alpha: {}, kFold: {}, witness: {} };

  for (const c of cechCases()) {
    out.cech[c.name] = attempt(
      () => tda.cechComplex(cloud(c.points, c.d), { maxRadius: c.maxRadius, maxSimplexDim: c.maxSimplexDim }),
      (r) => complexSummary(r, c.full)
    );
  }
  for (const c of cechErrorCases()) {
    out.cechErrors[c.name] = refusal(() =>
      tda.cechComplex(cloud(c.points, c.d), { maxRadius: c.maxRadius, maxSimplexDim: c.maxSimplexDim })
    );
  }
  for (const [name, fn, ...args] of rawErrorCases()) {
    out.rawErrors[name] = refusal(() => call((m) => m[fn](...args)));
  }
  for (const [name, fn, ...args] of rawCases()) {
    out.raw[name] = attempt(() => call((m) => m[fn](...args)), (r) => complexSummary(r, true));
  }
  for (const c of cechPersistenceCases()) {
    out.cechPersistence[c.name] = attempt(
      () => tda.cechPersistence(cloud(c.points, c.d), { maxRadius: c.maxRadius, maxSimplexDim: c.maxSimplexDim, coeff: c.coeff, complex: true }),
      (r) => ({ diagram: diagramSummary(r), complex: complexSummary(r.complex, false) })
    );
  }
  for (const c of delaunayCechCases()) {
    out.delaunayCech[c.name] = attempt(
      () => tda.delaunayCechComplex(cloud(c.points, c.d), { maxRadius: c.maxRadius, maxSimplexDim: c.maxSimplexDim }),
      (r) => complexSummary(r, false)
    );
  }
  for (const c of alphaCases()) {
    const opts = c.weights ? { weights: c.weights } : {};
    out.alpha[c.name] = attempt(
      () => tda.alphaPersistence(cloud(c.points, 3), { ...opts, complex: true }),
      (r) => ({ diagram: diagramSummary(r), complex: complexSummary(r.complex, false) })
    );
  }
  for (const c of kFoldCases()) {
    out.kFold[c.name] = attempt(
      () => tda.orderKDelaunayMosaicPersistence(cloud(c.points, 3), { k: c.k, complex: true }),
      (r) => ({ diagram: diagramSummary(r), complex: complexSummary(r.complex, false), diagnostics: r.complex.diagnostics })
    );
  }
  for (const c of witnessCases()) {
    out.witness[c.name] = attempt(
      () => tda.witnessComplex(cloud(c.points, c.d), { numLandmarks: c.landmarks, maxAlphaSquare: c.relaxation, maxSimplexDim: c.maxSimplexDim }),
      (r) => complexSummary(r, c.full)
    );
  }
  return out;
}
