/**
 * Review page orchestration: load datasets, load the WASM module once,
 * precompute every complex + its persistence ONCE, then drive all panels from
 * one shared t slider. Slider moves only re-filter precomputed simplices —
 * nothing is recomputed per tick.
 *
 * `@topolab/tda` resolves through the import map in index.html to the
 * built package (dist/index.js); load() fetches dist/tda.wasm next to it.
 */

import * as tda from '@topolab/tda';
import { PANELS, DATASET_ORDER, CHIP_TEXT } from './panels.mjs';
import { sortedFiniteSimplices, displayMaxFiltration } from './lib/filtration.mjs';
import { barcodeLayout, cursorX, diagramPairs } from './lib/barcode.mjs';
import { createSvgPanel } from './render2d.mjs';
import { createCanvasPanel } from './render3d.mjs';

const SVG_NS = 'http://www.w3.org/2000/svg';
const PLOT_W = 340;
const PLOT_H = 270;
const BAR_LABEL = 24;
const DIM_COLORS = { 0: '#2563eb', 1: '#dc2626', 2: '#059669' };
const BAR_W = 340 - BAR_LABEL;

const svgEl = (name, attrs) => {
  const node = document.createElementNS(SVG_NS, name);
  for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
  return node;
};
const htmlEl = (name, cls, text) => {
  const node = document.createElement(name);
  if (cls) node.className = cls;
  if (text !== undefined) node.textContent = text;
  return node;
};

function buildBarcode(pairs, dims, displayMax) {
  const height = dims.length * 40;
  const svg = svgEl('svg', {
    viewBox: `-${BAR_LABEL} 0 ${BAR_LABEL + BAR_W} ${height + 14}`,
    class: 'barcode',
    'data-role': 'barcode',
  });
  const layout = barcodeLayout(pairs, dims, displayMax, BAR_W, height, 22);
  for (const block of layout.dimRows) {
    if (block.count === 0) continue;
    svg.appendChild(svgEl('line', {
      x1: 0, x2: BAR_W, y1: block.y1, y2: block.y1,
      stroke: '#e2e8f0', 'stroke-width': 0.5,
    }));
    const label = svgEl('text', {
      x: 3 - BAR_LABEL, y: block.y0 + 10, class: 'dim-label', fill: DIM_COLORS[block.dim],
      stroke: '#ffffff', 'stroke-width': 3, 'paint-order': 'stroke',
    });
    label.textContent = `H${block.dim}`;
    svg.appendChild(label);
  }
  const barW = Math.min(3, Math.max(1.1, layout.rowH * 0.55));
  for (const bar of layout.bars) {
    svg.appendChild(svgEl('line', {
      x1: bar.x1.toFixed(1), x2: Math.max(bar.x2, bar.x1 + 1).toFixed(1),
      y1: bar.y.toFixed(1), y2: bar.y.toFixed(1),
      stroke: DIM_COLORS[bar.dim], 'stroke-width': barW,
      class: bar.essential ? 'bar essential' : 'bar',
    }));
    if (bar.essential) {
      // Arrowhead: the class is never destroyed inside the computed range.
      svg.appendChild(svgEl('path', {
        d: `M${BAR_W - 6} ${(bar.y - 3.2).toFixed(1)}L${BAR_W} ${bar.y.toFixed(1)}L${BAR_W - 6} ${(bar.y + 3.2).toFixed(1)}Z`,
        fill: DIM_COLORS[bar.dim],
      }));
    }
  }
  const cursor = svgEl('line', {
    x1: 0, x2: 0, y1: 0, y2: height, class: 'cursor',
    stroke: '#0f172a', 'stroke-width': 1, 'stroke-dasharray': '3 2',
  });
  svg.appendChild(cursor);
  // Axis caption.
  const axis = svgEl('text', { x: BAR_W - 3, y: height + 11, class: 'axis-label', 'text-anchor': 'end', fill: '#64748b' });
  axis.textContent = `filtration 0 to ${displayMax.toPrecision(3)}`;
  svg.appendChild(axis);

  const captionBits = layout.dimRows
    .map((b) => `H${b.dim}: ${b.count} shown${layout.hidden[b.dim] > 0 ? ` (+${layout.hidden[b.dim]} shorter)` : ''}`)
    .join(' | ');
  return {
    svg,
    caption: `longest bars per dimension — ${captionBits}`,
    setCursor(f) {
      const x = cursorX(f, displayMax, BAR_W).toFixed(1);
      cursor.setAttribute('x1', x);
      cursor.setAttribute('x2', x);
    },
  };
}

/**
 * The list with every face lowered to the smallest value among its cofaces.
 * persistence() takes monotone complexes only, and the Čech builders can emit
 * a face one ulp above a coface where the input's ties are not exact in double
 * precision; this is the lowering cechPersistence applies to the full Čech
 * complex (points in dimension 4 and up; below, it computes on the
 * Delaunay–Čech complex).
 */
function lowerToCofaceMinimum(simplices) {
  const key = (vs) => [...vs].sort((a, b) => a - b).join(',');
  const value = new Map(simplices.map((s) => [key(s.vertices), s.filtration]));
  const byDimDesc = [...simplices].sort((a, b) => b.vertices.length - a.vertices.length);
  for (const s of byDimDesc) {
    const v = value.get(key(s.vertices));
    if (s.vertices.length < 2) continue;
    for (let skip = 0; skip < s.vertices.length; skip++) {
      const face = key(s.vertices.filter((_, j) => j !== skip));
      if (value.get(face) > v) value.set(face, v);
    }
  }
  return simplices.map((s) => ({ vertices: s.vertices, filtration: value.get(key(s.vertices)) }));
}

function buildPanel(spec, computed, persistence) {
  const section = htmlEl('section', 'panel');
  section.dataset.panel = spec.id;
  section.dataset.complex = spec.complex;

  const header = htmlEl('header');
  header.appendChild(htmlEl('h3', null, `${spec.dataset} - ${spec.title}`));
  const chips = htmlEl('div', 'chips');
  const chip = htmlEl('span', `chip chip-${spec.complex}`, CHIP_TEXT[spec.complex]);
  chip.dataset.role = 'chip';
  chips.appendChild(chip);
  header.appendChild(chips);
  const params = htmlEl('div', 'params', spec.params);
  params.dataset.role = 'params';
  header.appendChild(params);
  if (spec.note) header.appendChild(htmlEl('div', 'note', spec.note));
  section.appendChild(header);

  const is3d = computed.dimension === 3;
  const renderer = is3d
    ? createCanvasPanel(computed, PLOT_W, PLOT_H)
    : createSvgPanel(computed, PLOT_W, PLOT_H);

  // Slider range: this panel's own [0, max finite filtration] (with the
  // documented near-degenerate-alpha guard in displayMaxFiltration).
  const sorted = sortedFiniteSimplices(computed.simplices);
  const displayMax = displayMaxFiltration(sorted, persistence.pairs);
  section.dataset.displayMax = String(displayMax);

  const plotWrap = htmlEl('div', 'plot-wrap');
  plotWrap.appendChild(renderer.svg);
  section.appendChild(plotWrap);
  if (is3d) {
    const hint = htmlEl('p', 'orbit-hint', 'Drag or use arrow keys to rotate · Home resets view');
    hint.id = `orbit-${spec.id}`;
    renderer.svg.setAttribute('aria-label', `${spec.dataset} — ${spec.title}, 3D geometry`);
    renderer.svg.setAttribute('aria-describedby', hint.id);
    section.appendChild(hint);
  }

  const dims = is3d ? [0, 1, 2] : [0, 1];
  const barcode = buildBarcode(persistence.pairs, dims, displayMax);
  section.appendChild(barcode.svg);
  section.appendChild(htmlEl('div', 'barcode-caption', barcode.caption));

  // Toggles.
  const toggles = htmlEl('div', 'toggles');
  let refresh = () => {};
  const addToggle = (label, initial, apply) => {
    const lab = htmlEl('label', 'toggle');
    const box = document.createElement('input');
    box.type = 'checkbox';
    box.checked = initial;
    box.addEventListener('change', () => {
      apply(box.checked);
      refresh();
    });
    lab.appendChild(box);
    lab.appendChild(document.createTextNode(label));
    toggles.appendChild(lab);
    apply(initial);
  };
  if (computed.glyphs) addToggle('ellipsoid glyphs at t', spec.glyphsOn === true, (on) => renderer.setGlyphs(on));
  if (computed.normals) addToggle('normal arrows', true, (on) => renderer.setNormals(on));
  if (toggles.childNodes.length > 0) header.appendChild(toggles);

  let lastF = 0;
  const update = (t, paint = true) => {
    lastF = t * displayMax;
    if (!paint) return;
    const counts = renderer.update(lastF);
    barcode.setCursor(lastF);
    section.dataset.visibleEdges = String(counts.edges);
    section.dataset.visibleSimplices = String(counts.simplices);
    const label = spec.complex === 'wing' ? 'at scale ε' : 'f';
    params.textContent = `${spec.params} | ${label} = ${lastF.toPrecision(3)}`;
  };
  refresh = () => renderer.update(lastF);
  return { section, update };
}

async function boot() {
  const status = document.getElementById('status');
  const say = (msg) => {
    status.textContent = msg;
  };

  say('loading datasets...');
  const datasets = {};
  await Promise.all(
    DATASET_ORDER.map(async (name) => {
      const res = await fetch(new URL(`./datasets/${name}.json`, import.meta.url));
      if (!res.ok) throw new Error(`failed to load dataset ${name}: HTTP ${res.status}`);
      datasets[name] = await res.json();
    }),
  );

  say('loading WASM module...');
  await tda.load();

  const grid = document.getElementById('grid');
  const panels = [];
  let failed = 0;
  const t0 = performance.now();
  for (const dsName of DATASET_ORDER) {
    const row = htmlEl('div', 'dataset-row');
    const head = htmlEl('h2', null, dsName);
    const ds = datasets[dsName];
    head.title = ds.description || '';
    row.appendChild(head);
    const cells = htmlEl('div', 'dataset-panels');
    row.appendChild(cells);
    grid.appendChild(row);
    for (const spec of PANELS.filter((p) => p.dataset === dsName)) {
      say(`computing ${spec.id}...`);
      // Give the browser a paint between synchronous WASM computations.
      await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
      try {
        // Precompute complex + persistence once; slider moves never recompute.
        const computed = spec.build(tda, ds);
        // Builders return typed arrays; the panels read { vertices, filtration }
        // objects.
        computed.simplices = tda.materialize(computed.result);
        const finite = computed.simplices.filter((s) => Number.isFinite(s.filtration));
        const diagram = tda.persistence(tda.flatten(lowerToCofaceMinimum(finite), computed.result.scale));
        // The barcode reads { dimension, birth, death } objects.
        const persistence = { pairs: diagramPairs(diagram) };
        const panel = buildPanel(spec, computed, persistence);
        panel.update(Number(document.getElementById('t-slider').value));
        cells.appendChild(panel.section);
        panels.push(panel);
      } catch (error) {
        failed += 1;
        console.error(`Panel ${spec.id} failed`, error);
        const card = htmlEl('section', 'panel panel-error');
        card.dataset.panel = spec.id;
        card.appendChild(htmlEl('h3', null, `${spec.dataset} - ${spec.title}`));
        card.appendChild(htmlEl('p', null, 'This panel could not be computed. Other panels remain available.'));
        card.appendChild(htmlEl('p', 'note', error instanceof Error ? error.message : String(error)));
        cells.appendChild(card);
      }
    }
  }
  say(`${panels.length} panels ready in ${((performance.now() - t0) / 1000).toFixed(1)} s${failed ? ` · ${failed} unavailable` : ''}`);
  grid.setAttribute('aria-busy', 'false');

  const slider = document.getElementById('t-slider');
  const tLabel = document.getElementById('t-value');
  let currentT = Number(slider.value);
  const visiblePanels = new Set();
  const pendingPaints = new Set();
  let paintTimer = 0;
  // One visible panel per browser turn; repeated input replaces state, not work.
  const paintNext = () => {
    paintTimer = 0;
    const panel = pendingPaints.values().next().value;
    if (!panel) return;
    pendingPaints.delete(panel);
    if (visiblePanels.has(panel)) panel.update(currentT);
    if (pendingPaints.size) paintTimer = window.setTimeout(paintNext, 32);
  };
  const queuePaint = (panel) => {
    pendingPaints.add(panel);
    if (!paintTimer) paintTimer = window.setTimeout(paintNext, 32);
  };
  const bySection = new Map(panels.map((panel) => [panel.section, panel]));
  const observer = new IntersectionObserver((entries) => {
    for (const entry of entries) {
      const panel = bySection.get(entry.target);
      if (entry.isIntersecting) {
        visiblePanels.add(panel);
        queuePaint(panel);
      } else {
        visiblePanels.delete(panel);
        pendingPaints.delete(panel);
      }
    }
  });
  for (const panel of panels) observer.observe(panel.section);
  const setT = (t) => {
    currentT = t;
    tLabel.textContent = t.toFixed(3);
    // Keep the filtration state current everywhere; only visible plots are painted.
    for (const panel of panels) panel.update(t, false);
    for (const panel of visiblePanels) queuePaint(panel);
  };
  slider.addEventListener('input', () => setT(Number(slider.value)));

  // At most four filtration updates per second; painting also yields between panels.
  const playBtn = document.getElementById('play');
  let playing = false;
  let lastTick = 0;
  let playbackTimer = 0;
  const SWEEP_SECONDS = 9;
  const frame = () => {
    if (!playing) return;
    const now = performance.now();
    const dt = Math.min(0.5, (now - lastTick) / 1000);
    lastTick = now;
    let t = Number(slider.value) + dt / SWEEP_SECONDS;
    if (t > 1) t = 0;
    slider.value = String(t);
    setT(t);
    playbackTimer = window.setTimeout(frame, 250);
  };
  const setPlaying = (value) => {
    clearTimeout(playbackTimer);
    playbackTimer = 0;
    playing = value;
    playBtn.textContent = playing ? 'pause' : 'play';
    if (playing) {
      lastTick = performance.now();
      playbackTimer = window.setTimeout(frame, 250);
    }
  };
  playBtn.addEventListener('click', () => setPlaying(!playing));
  document.addEventListener('visibilitychange', () => {
    if (document.hidden) setPlaying(false);
  });

  setT(Number(slider.value));
  slider.disabled = panels.length === 0;
  playBtn.disabled = panels.length === 0;
  document.body.dataset.ready = failed ? 'partial' : '1';
}

boot().catch((err) => {
  console.error(err);
  const status = document.getElementById('status');
  status.textContent = `BOOT FAILED: ${err.message}`;
  document.body.dataset.ready = 'error';
  document.getElementById('grid').setAttribute('aria-busy', 'false');
});
