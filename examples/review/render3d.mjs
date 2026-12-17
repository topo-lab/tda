/**
 * Canvas renderer for the 3D panels: hand-rolled orthographic projection with
 * drag-to-rotate (plain math, no engine — this is a review page). Every frame
 * projects the vertex positions once, then draws the triangles/edges/points
 * present at the current filtration value from the filtration-sorted arrays.
 * Tetrahedra are part of the computation (correct H2 deaths) but are not drawn.
 */

import { sortedFiniteSimplices, splitByDimension, visibleCount } from './lib/filtration.mjs';
import { dataBounds } from './lib/geometry.mjs';
import { IDENTITY3, dragRotate, orthoProject, fitView } from './lib/project3d.mjs';

export function createCanvasPanel(computed, width, height) {
  const { positions, glyphs } = computed;
  const canvas = document.createElement('canvas');
  const dpr = (typeof devicePixelRatio === 'number' && devicePixelRatio) || 1;
  canvas.width = Math.round(width * dpr);
  canvas.height = Math.round(height * dpr);
  canvas.style.width = '100%';
  canvas.style.height = 'auto';
  canvas.tabIndex = 0;
  canvas.setAttribute('role', 'group');
  canvas.className = 'plot-canvas';
  canvas.dataset.role = 'plot';
  const ctx = canvas.getContext('2d');
  ctx.scale(dpr, dpr);

  const bounds = dataBounds(positions, 3);
  const view = fitView(bounds, width, height, 14);
  const nPts = positions.length / 3;
  const sorted = sortedFiniteSimplices(computed.simplices);
  const byDim = splitByDimension(sorted, 2);
  // The ellipsoid at value f: semi-axes radiusAt(f) * semiAxes ('radius'
  // scale: f; 'twiceRadius' scale: f / 2).
  const radiusAt = computed.result.scale === 'radius' ? (f) => f : (f) => f / 2;

  // Start slightly tilted so depth is visible before the first drag.
  const initialRotation = () => dragRotate(dragRotate(IDENTITY3, 40, 0), 0, 28);
  let rot = initialRotation();
  let curT = 0;
  let glyphsOn = false;
  const px = new Float64Array(nPts);
  const py = new Float64Array(nPts);

  function projectAll() {
    for (let i = 0; i < nPts; i++) {
      const p = orthoProject(positions[3 * i], positions[3 * i + 1], positions[3 * i + 2], rot, view);
      px[i] = p.x;
      py[i] = p.y;
    }
  }

  function drawGlyphs(tFilt) {
    // Three principal ellipses per fitted ellipsoid, scaled to radiusAt(f) * semiAxes.
    ctx.strokeStyle = 'rgba(217, 70, 239, 0.35)';
    ctx.lineWidth = 0.6;
    const SEG = 18;
    ctx.beginPath();
    for (const geo of glyphs) {
      const c = geo.center;
      for (const [a, b] of [[0, 1], [0, 2], [1, 2]]) {
        const ra = radiusAt(tFilt) * geo.semiAxes[a];
        const rb = radiusAt(tFilt) * geo.semiAxes[b];
        const ea = geo.frame[a];
        const eb = geo.frame[b];
        for (let s = 0; s <= SEG; s++) {
          const ang = (2 * Math.PI * s) / SEG;
          const ca = Math.cos(ang) * ra;
          const cb = Math.sin(ang) * rb;
          const p = orthoProject(
            c[0] + ca * ea[0] + cb * eb[0],
            c[1] + ca * ea[1] + cb * eb[1],
            c[2] + ca * ea[2] + cb * eb[2],
            rot, view,
          );
          if (s === 0) ctx.moveTo(p.x, p.y);
          else ctx.lineTo(p.x, p.y);
        }
      }
    }
    ctx.stroke();
  }

  function draw() {
    ctx.clearRect(0, 0, width, height);
    projectAll();
    const tFilt = curT;
    if (glyphs && glyphsOn) drawGlyphs(tFilt);

    const nTris = visibleCount(byDim[2], tFilt);
    ctx.fillStyle = 'rgba(59, 130, 246, 0.05)';
    ctx.beginPath();
    for (let i = 0; i < nTris; i++) {
      const v = byDim[2][i].vertices;
      ctx.moveTo(px[v[0]], py[v[0]]);
      ctx.lineTo(px[v[1]], py[v[1]]);
      ctx.lineTo(px[v[2]], py[v[2]]);
      ctx.closePath();
    }
    ctx.fill();

    const nEdges = visibleCount(byDim[1], tFilt);
    ctx.strokeStyle = 'rgba(71, 85, 105, 0.30)';
    ctx.lineWidth = 0.7;
    ctx.beginPath();
    for (let i = 0; i < nEdges; i++) {
      const v = byDim[1][i].vertices;
      ctx.moveTo(px[v[0]], py[v[0]]);
      ctx.lineTo(px[v[1]], py[v[1]]);
    }
    ctx.stroke();

    const nVerts = visibleCount(byDim[0], tFilt);
    // Large mosaics (k-fold at k=3 has ~3.9k vertices) get smaller, lighter
    // markers so mid-filtration structure stays readable.
    const big = nPts > 1000;
    ctx.fillStyle = big ? 'rgba(15, 23, 42, 0.5)' : '#0f172a';
    const half = big ? 0.8 : 1.4;
    for (let i = 0; i < nVerts; i++) {
      const v = byDim[0][i].vertices[0];
      ctx.fillRect(px[v] - half, py[v] - half, 2 * half, 2 * half);
    }
    return { edges: nEdges, simplices: nTris + nEdges + nVerts };
  }

  // Pointer capture and keyboard controls share the same orbit operation.
  let activePointer = null;
  let lastX = 0;
  let lastY = 0;
  canvas.addEventListener('pointerdown', (e) => {
    if (e.button !== 0 || activePointer !== null) return;
    activePointer = e.pointerId;
    lastX = e.clientX;
    lastY = e.clientY;
    canvas.focus({ preventScroll: true });
    canvas.setPointerCapture(e.pointerId);
    canvas.classList.add('is-dragging');
  });
  canvas.addEventListener('pointermove', (e) => {
    if (activePointer !== e.pointerId) return;
    rot = dragRotate(rot, e.clientX - lastX, e.clientY - lastY);
    lastX = e.clientX;
    lastY = e.clientY;
    draw();
  });
  const endDrag = (e) => {
    if (activePointer !== e.pointerId) return;
    activePointer = null;
    canvas.classList.remove('is-dragging');
    if (canvas.hasPointerCapture(e.pointerId)) canvas.releasePointerCapture(e.pointerId);
  };
  canvas.addEventListener('pointerup', endDrag);
  canvas.addEventListener('pointercancel', endDrag);
  canvas.addEventListener('lostpointercapture', endDrag);
  canvas.addEventListener('keydown', (e) => {
    if (e.altKey || e.ctrlKey || e.metaKey) return;
    const step = e.shiftKey ? 32 : 12;
    const directions = { ArrowLeft: [-step, 0], ArrowRight: [step, 0], ArrowUp: [0, -step], ArrowDown: [0, step] };
    if (e.key === 'Home') rot = initialRotation();
    else if (directions[e.key]) rot = dragRotate(rot, ...directions[e.key]);
    else return;
    e.preventDefault();
    draw();
  });

  return {
    svg: canvas, // same slot as the SVG panels
    update(tFilt) {
      curT = tFilt;
      return draw();
    },
    setGlyphs(on) {
      glyphsOn = on;
    },
    setNormals() {},
  };
}
