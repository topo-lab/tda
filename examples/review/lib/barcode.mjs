/**
 * Barcode layout as pure box math (DOM-free; the page turns these boxes into
 * SVG rects/lines). Persistence pairs are { dimension, birth, death } objects
 * (diagramPairs builds them from a diagram), death === null or Infinity for
 * essential classes.
 */

/**
 * The pairs of a diagram { pairs: Float64Array[] } (pairs[k] = [birth, death,
 * …] for H_k, as persistence() returns it) as { dimension, birth, death }
 * objects, dimension by dimension, in the diagram's order. Essential classes
 * keep death = Infinity.
 */
export function diagramPairs(diagram) {
  const out = [];
  diagram.pairs.forEach((p, dimension) => {
    for (let i = 0; i < p.length; i += 2) out.push({ dimension, birth: p[i], death: p[i + 1] });
  });
  return out;
}

const lifetime = (p, displayMax) =>
  (p.death === null || !Number.isFinite(p.death) ? displayMax : p.death) - p.birth;

/**
 * Layout the barcode strip for one panel.
 *
 * dims           homology dimensions to show, in row order (e.g. [0, 1] in 2D)
 * displayMax     right edge of the filtration axis (the panel's slider range)
 * width, height  drawing area in px
 * maxBarsPerDim  the longest-lived bars are kept per dimension; the rest are
 *                counted in `hidden` so the caption can stay accurate
 *
 * Returns { bars, dimRows, hidden } where each bar is
 * { dim, x1, x2, y, essential, birth, death } in pixel coordinates.
 * Zero-length pairs (birth === death) are dropped and counted as hidden noise.
 */
export function barcodeLayout(pairs, dims, displayMax, width, height, maxBarsPerDim = 22) {
  const hidden = {};
  const kept = [];
  for (const dim of dims) {
    const all = pairs.filter(
      (p) => p.dimension === dim && Number.isFinite(p.birth) && lifetime(p, displayMax) > 0,
    );
    all.sort((a, b) => lifetime(b, displayMax) - lifetime(a, displayMax) || a.birth - b.birth);
    const take = all.slice(0, maxBarsPerDim);
    take.sort((a, b) => a.birth - b.birth || a.death - b.death);
    hidden[dim] = pairs.filter((p) => p.dimension === dim).length - take.length;
    kept.push({ dim, bars: take });
  }
  const totalBars = kept.reduce((n, g) => n + g.bars.length, 0);
  const rowH = totalBars > 0 ? height / totalBars : height;
  const xOf = (v) => (displayMax > 0 ? (Math.min(v, displayMax) / displayMax) * width : 0);
  const bars = [];
  const dimRows = [];
  let row = 0;
  for (const g of kept) {
    const y0 = row * rowH;
    for (const p of g.bars) {
      const essential = p.death === null || !Number.isFinite(p.death);
      bars.push({
        dim: g.dim,
        x1: xOf(p.birth),
        x2: essential ? width : xOf(p.death),
        y: (row + 0.5) * rowH,
        essential,
        birth: p.birth,
        death: essential ? null : p.death,
      });
      row++;
    }
    dimRows.push({ dim: g.dim, y0, y1: row * rowH, count: g.bars.length });
  }
  return { bars, dimRows, hidden, rowH };
}

/** X pixel of the slider cursor on the same axis as barcodeLayout. */
export function cursorX(t, displayMax, width) {
  if (displayMax <= 0) return 0;
  return (Math.max(0, Math.min(t, displayMax)) / displayMax) * width;
}
