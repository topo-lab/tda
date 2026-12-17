/**
 * SVG renderer for the 2D panels: points, edges, and semi-transparent
 * triangles present at the current filtration value.
 *
 * Rendering strategy (why buckets): the largest 2D panel holds ~35k simplices.
 * One SVG node per simplex would mean ~170k DOM nodes across the page and a
 * full-page repaint per slider tick. Instead each layer's filtration-sorted
 * simplices are pre-joined into ~90 bucket <path> elements toggled wholesale,
 * plus ONE boundary path rebuilt exactly per tick — per-tick work is
 * O(n / buckets) and the drawing is still exact at every t.
 */

import { sortedFiniteSimplices, splitByDimension, visibleCount, bucketize } from './lib/filtration.mjs';
import { dataBounds, fitTransform } from './lib/geometry.mjs';

const SVG_NS = 'http://www.w3.org/2000/svg';
const NUM_BUCKETS = 90;

const el = (name, attrs) => {
  const node = document.createElementNS(SVG_NS, name);
  for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
  return node;
};
const r2 = (v) => Math.round(v * 100) / 100;

function makeLayer(parent, simplices, toPx, segOf, attrs) {
  const g = el('g', attrs);
  parent.appendChild(g);
  const segs = simplices.map((s) => segOf(s.vertices.map(toPx)));
  const buckets = bucketize(simplices, NUM_BUCKETS);
  const bucketEls = buckets.map((b) => {
    const p = el('path', { d: segs.slice(b.start, b.end).join('') || 'M0 0', display: 'none' });
    g.appendChild(p);
    return p;
  });
  const partial = el('path', { d: '' });
  g.appendChild(partial);
  let shownFull = 0;
  let lastLo = -1;
  let lastHi = -1;
  return {
    simplices,
    update(tFilt) {
      const vis = visibleCount(simplices, tFilt);
      let full = 0;
      while (full < buckets.length && buckets[full].end <= vis) full++;
      for (let i = shownFull; i < full; i++) bucketEls[i].removeAttribute('display');
      for (let i = full; i < shownFull; i++) bucketEls[i].setAttribute('display', 'none');
      shownFull = full;
      const lo = full < buckets.length ? buckets[full].start : vis;
      if (lo !== lastLo || vis !== lastHi) {
        partial.setAttribute('d', segs.slice(lo, vis).join('') || 'M0 0');
        lastLo = lo;
        lastHi = vis;
      }
      return vis;
    },
  };
}

/**
 * Build one 2D panel plot. Returns { svg, update(tFilt), setGlyphs, setNormals }.
 * update returns { edges, simplices } — the exact counts at the given
 * filtration value, used for the panels' data attributes.
 */
export function createSvgPanel(computed, width, height) {
  const { positions, glyphs, normals } = computed;
  const svg = el('svg', {
    viewBox: `0 0 ${width} ${height}`,
    class: 'plot-svg',
    'data-role': 'plot',
  });
  const bounds = dataBounds(positions, 2);
  const tf = fitTransform(bounds, width, height, 16);
  const toPx = (v) => [r2(tf.ox + tf.scale * positions[2 * v]), r2(tf.oy - tf.scale * positions[2 * v + 1])];

  const sorted = sortedFiniteSimplices(computed.simplices);
  const byDim = splitByDimension(sorted, 2);
  // The ellipsoid at value f: semi-axes radiusAt(f) * semiAxes, the radius
  // being f itself on the Čech scale ('radius') and f / 2 on the Rips-type ellipsoid scale
  // ('twiceRadius').
  const radiusAt = computed.result.scale === 'radius' ? (f) => f : (f) => f / 2;

  // Ellipsoid glyphs sit under the complex so edges stay readable.
  let glyphEls = null;
  if (glyphs) {
    const g = el('g', { class: 'glyphs', fill: 'rgba(217, 70, 239, 0.05)', stroke: '#d946ef', 'stroke-width': '0.7', display: 'none' });
    svg.appendChild(g);
    glyphEls = glyphs.map((geo) => {
      const [px, py] = [tf.ox + tf.scale * geo.center[0], tf.oy - tf.scale * geo.center[1]];
      // frame[0] is the tangent (major) axis; SVG y points down, so the data
      // angle flips sign on screen.
      const deg = (-Math.atan2(geo.frame[0][1], geo.frame[0][0]) * 180) / Math.PI;
      const e = el('ellipse', { cx: r2(px), cy: r2(py), rx: 0, ry: 0, transform: `rotate(${r2(deg)} ${r2(px)} ${r2(py)})` });
      g.appendChild(e);
      return { e, a0: geo.semiAxes[0], a1: geo.semiAxes[1] };
    });
    glyphEls.group = g;
  }

  const tris = makeLayer(
    svg, byDim[2], toPx,
    (p) => `M${p[0][0]} ${p[0][1]}L${p[1][0]} ${p[1][1]}L${p[2][0]} ${p[2][1]}Z`,
    { class: 'tris', fill: 'rgba(59, 130, 246, 0.09)', stroke: 'none' },
  );
  const edges = makeLayer(
    svg, byDim[1], toPx,
    (p) => `M${p[0][0]} ${p[0][1]}L${p[1][0]} ${p[1][1]}`,
    { class: 'edges', stroke: '#475569', 'stroke-width': '0.8', 'stroke-opacity': '0.65', fill: 'none' },
  );

  // Wing normal arrows (static direction, fixed 13 px length, toggleable).
  let normalsG = null;
  if (normals) {
    normalsG = el('g', { class: 'normals', stroke: '#16a34a', 'stroke-width': '1', fill: '#16a34a', display: 'none' });
    svg.appendChild(normalsG);
    const L = 13;
    for (let i = 0; i < positions.length / 2; i++) {
      const [px, py] = toPx(i);
      const dx = normals[2 * i] * L;
      const dy = -normals[2 * i + 1] * L; // screen y flip
      const tx = px + dx;
      const ty = py + dy;
      normalsG.appendChild(el('line', { x1: px, y1: py, x2: r2(tx), y2: r2(ty) }));
      const hx = -dy / L;
      const hy = dx / L;
      normalsG.appendChild(el('path', {
        d: `M${r2(tx)} ${r2(ty)}L${r2(tx - dx * 0.25 + hx * 2.4)} ${r2(ty - dy * 0.25 + hy * 2.4)}L${r2(tx - dx * 0.25 - hx * 2.4)} ${r2(ty - dy * 0.25 - hy * 2.4)}Z`,
        stroke: 'none',
      }));
    }
  }

  // Points (2D vertices are all created at filtration 0, but filter anyway).
  const ptsG = el('g', { class: 'pts', fill: '#0f172a' });
  svg.appendChild(ptsG);
  const ptEls = byDim[0].map((s) => {
    const [px, py] = toPx(s.vertices[0]);
    const c = el('circle', { cx: px, cy: py, r: 2.2, display: 'none' });
    ptsG.appendChild(c);
    return c;
  });
  let shownPts = 0;
  let glyphsVisible = false;

  return {
    svg,
    update(tFilt) {
      const nt = tris.update(tFilt);
      const ne = edges.update(tFilt);
      const np = visibleCount(byDim[0], tFilt);
      for (let i = shownPts; i < np; i++) ptEls[i].removeAttribute('display');
      for (let i = np; i < shownPts; i++) ptEls[i].setAttribute('display', 'none');
      shownPts = np;
      if (glyphEls && glyphsVisible) {
        const s = tf.scale * radiusAt(tFilt);
        for (const { e, a0, a1 } of glyphEls) {
          e.setAttribute('rx', r2(s * a0));
          e.setAttribute('ry', r2(s * a1));
        }
      }
      return { edges: ne, simplices: nt + ne + np };
    },
    setGlyphs(on) {
      glyphsVisible = on;
      if (glyphEls) {
        if (on) glyphEls.group.removeAttribute('display');
        else glyphEls.group.setAttribute('display', 'none');
      }
    },
    setNormals(on) {
      if (normalsG) {
        if (on) normalsG.removeAttribute('display');
        else normalsG.setAttribute('display', 'none');
      }
    },
  };
}
