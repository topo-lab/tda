// Mapper fixtures. Deterministic: mulberry32 PRNG, fixed seed. The expected
// nerve is stated in test/mapper_record.test.mjs by inspection of the
// geometry (two circles -> two cycles); nothing here is an oracle.
//
// Usage: cd test/fixtures/mapper && node gen_mapper_fixtures.mjs
import { writeFileSync } from 'node:fs';
const mulberry32 = (a) => () => { a |= 0; a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
const gauss = (rnd) => { const u = 1 - rnd(), v = rnd(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); };
const round = (x) => Math.round(x * 1e6) / 1e6;
{ // two concentric circles, radii 1 and 0.6, jitter sigma 0.01, height lens
  const rnd = mulberry32(2026), pts = [];
  const circle = (r, n) => { for (let i = 0; i < n; i++) { const a = (2 * Math.PI * i) / n; pts.push(round(r * Math.cos(a) + 0.01 * gauss(rnd)), round(r * Math.sin(a) + 0.01 * gauss(rnd))); } };
  circle(1, 120);   // points 0..119
  circle(0.6, 72);  // points 120..191
  const fixture = {
    name: 'two_circles_2d',
    dimension: 2,
    seed: 2026,
    description: 'Outer circle r=1 (n=120, points 0..119) and inner circle r=0.6 (n=72, points 120..191), jitter sigma 0.01. Height lens (y), 8 intervals, overlap 0.3, epsilon 0.15. Inner radius chosen so that y = +-0.6 falls inside exactly one interval (not an overlap), which keeps each circle a clean cycle: outer 14 nodes, inner 10 nodes.',
    points: pts,
    mapper: {
      filter: { method: 'coordinate', axis: 1 },
      cover: { intervals: 8, overlap: 0.3 },
      cluster: { method: 'threshold_components', epsilon: 0.15 },
    },
  };
  writeFileSync(`${fixture.name}.json`, JSON.stringify(fixture));
  console.log(`${fixture.name}: ${pts.length / 2} pts`);
}
