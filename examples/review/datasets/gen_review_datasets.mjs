// Canonical datasets for cross-complex human review. Deterministic: mulberry32 PRNG,
// fixed seeds. Same cloud rendered under every applicable complex — the founder's
// review compares constructions, not datasets.
import { writeFileSync } from 'node:fs';
const mulberry32 = (a) => () => { a |= 0; a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
const gauss = (rnd) => { const u = 1 - rnd(), v = rnd(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); };
const ds = [];
{ // noisy circle — the baseline story for every 2D complex
  const rnd = mulberry32(42), pts = [], n = 60;
  for (let i = 0; i < n; i++) { const a = (2 * Math.PI * i) / n; pts.push(Math.cos(a) + 0.05 * gauss(rnd), Math.sin(a) + 0.05 * gauss(rnd)); }
  ds.push({ name: 'noisy_circle_2d', dimension: 2, seed: 42, points: pts, description: 'Unit circle, n=60, sigma=0.05. H1=1 expected.', complexes: ['alpha','cech','rips','ellipsoid','wing','box'] });
}
{ // anisotropic ellipse — where ellipsoid/wing should beat balls
  const rnd = mulberry32(7), pts = [], n = 60;
  for (let i = 0; i < n; i++) { const a = (2 * Math.PI * i) / n; pts.push(2 * Math.cos(a) + 0.03 * gauss(rnd), 0.6 * Math.sin(a) + 0.03 * gauss(rnd)); }
  ds.push({ name: 'ellipse_2d', dimension: 2, seed: 7, points: pts, description: 'Anisotropic 2:0.6 ellipse, n=60. Sparse along the ends; anisotropic complexes should hold H1 longer than balls.', complexes: ['alpha','cech','rips','ellipsoid','wing','box'] });
}
{ // dog bone — the wing paper's own bottleneck example (two lobes + thin neck)
  const rnd = mulberry32(13), pts = [];
  const lobe = (cx, m) => { for (let i = 0; i < 26; i++) { const a = (2 * Math.PI * i) / 26; pts.push(cx + 0.55 * Math.cos(a) + 0.02 * gauss(rnd), 0.55 * Math.sin(a) * m + 0.02 * gauss(rnd)); } };
  lobe(-0.9, 1); lobe(0.9, 1);
  for (let i = 1; i < 8; i++) { const x = -0.35 + (0.7 * i) / 8; pts.push(x + 0.02 * gauss(rnd), 0.18 + 0.02 * gauss(rnd)); pts.push(x + 0.02 * gauss(rnd), -0.18 + 0.02 * gauss(rnd)); }
  ds.push({ name: 'dogbone_2d', dimension: 2, seed: 13, points: pts, description: 'Two lobes + thin neck (wing paper motif). Premature neck-bridging is the failure balls exhibit and wings suppress. H1=2 expected at the right scale.', complexes: ['alpha','cech','rips','ellipsoid','wing','box'] });
}
{ // sphere sample — 3D H2 story
  const rnd = mulberry32(99), pts = [], n = 150, phi = Math.PI * (3 - Math.sqrt(5));
  for (let i = 0; i < n; i++) { const y = 1 - (2 * i) / (n - 1), r = Math.sqrt(Math.max(0, 1 - y * y)), t = phi * i; pts.push(r * Math.cos(t) + 0.02 * gauss(rnd), y + 0.02 * gauss(rnd), r * Math.sin(t) + 0.02 * gauss(rnd)); }
  ds.push({ name: 'sphere_3d', dimension: 3, seed: 99, points: pts, description: 'Fibonacci sphere n=150, jittered. H2=1 expected; k-fold at k=1 vs k=2 contrasts density sensitivity.', complexes: ['alpha','cech','rips','ellipsoid','kfold','box'] });
}
{ // two nested densities — the k-fold discriminator a plain union cannot see
  const rnd = mulberry32(1234), pts = [];
  for (let i = 0; i < 200; i++) { const a = 2 * Math.PI * rnd(); const r = 1 + 0.04 * gauss(rnd); pts.push(r * Math.cos(a), r * Math.sin(a), 0.04 * gauss(rnd)); }
  for (let i = 0; i < 40; i++) { const a = 2 * Math.PI * rnd(); const r = 0.45 + 0.04 * gauss(rnd); pts.push(r * Math.cos(a), r * Math.sin(a), 0.04 * gauss(rnd)); }
  ds.push({ name: 'dense_ring_sparse_ring_3d', dimension: 3, seed: 1234, points: pts, description: 'Dense outer ring (n=200) + sparse inner ring (n=40), embedded in 3D. k=1 sees both H1 loops; k>=3 suppresses the sparse one — the density-sensitivity demo.', complexes: ['alpha','kfold'] });
}
for (const d of ds) writeFileSync(`${d.name}.json`, JSON.stringify(d));
console.log(ds.map(d => `${d.name}: ${d.points.length / d.dimension} pts`).join('\n'));
