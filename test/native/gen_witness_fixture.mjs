// Generates witness_fixture.hpp from the CGAL-backed WASM build.
// The fixture is the TDD oracle for the permissive (CGAL-free) weak witness
// complex: same points, landmark count, relaxation and dimension cap must
// yield the same simplices and filtration values.
//
// Landmark selection is pinned only indirectly — the WASM API does not return
// the landmark set — but vertex ids ARE landmark positions in
// farthest-point-selection order, so any divergence in the selected landmarks
// or in their order relabels or reshapes the complex. The `all_landmarks_*`
// cases (numLandmarks === numPoints) exist specifically to pin that ordering:
// there the landmark set is fixed and only the FPS permutation can vary.
//
// Usage: node gen_witness_fixture.mjs
import { GudhiPersistentCohomology } from '../../dist/index.js';
import { writeFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

// Deterministic xorshift PRNG so the fixture is reproducible.
function makeRng(seed) {
  let s = BigInt(seed);
  return () => {
    s ^= s << 13n; s &= 0xffffffffffffffffn;
    s ^= s >> 7n;
    s ^= s << 17n; s &= 0xffffffffffffffffn;
    return Number(BigInt.asIntN(64, s)) / 9223372036854775807;
  };
}

function randomPoints(n, dim, scale, seed) {
  const rng = makeRng(seed);
  const pts = [];
  for (let i = 0; i < n * dim; i++) pts.push(rng() * scale);
  return pts;
}

// Integer grid: every pairwise squared distance is an exact integer, so the
// nearest-landmark ordering is saturated with exact ties. This is where a
// stable-sort-by-index tie-break would diverge from CGAL's kd-tree order if
// the two disagreed.
function grid2d(side, step) {
  const pts = [];
  for (let i = 0; i < side; i++) {
    for (let j = 0; j < side; j++) pts.push(i * step, j * step);
  }
  return pts;
}

function collinear3d(n, seed) {
  const rng = makeRng(seed);
  const pts = [];
  for (let i = 0; i < n; i++) {
    const t = Math.round(rng() * 1024) / 1024;
    pts.push(t, 2 * t, 3 * t);
  }
  return pts;
}

const cases = [
  // Relaxation sweep on one fixed point cloud: alpha^2 = 0 gives the
  // "nearest landmark only" nerve, larger values grow the complex.
  { name: 'random3d_30_l8_a0_d2',   points: randomPoints(30, 3, 4, 12345), dim: 3, landmarks: 8,  alpha2: 0.0, maxDim: 2 },
  { name: 'random3d_30_l8_a05_d2',  points: randomPoints(30, 3, 4, 12345), dim: 3, landmarks: 8,  alpha2: 0.5, maxDim: 2 },
  { name: 'random3d_30_l8_a2_d3',   points: randomPoints(30, 3, 4, 12345), dim: 3, landmarks: 8,  alpha2: 2.0, maxDim: 3 },
  // Dimension cap sweep on a dense configuration.
  { name: 'random3d_50_l12_a3_d1',  points: randomPoints(50, 3, 4, 67890), dim: 3, landmarks: 12, alpha2: 3.0, maxDim: 1 },
  { name: 'random3d_50_l12_a3_d3',  points: randomPoints(50, 3, 4, 67890), dim: 3, landmarks: 12, alpha2: 3.0, maxDim: 3 },
  { name: 'random3d_50_l12_a3_d0',  points: randomPoints(50, 3, 4, 67890), dim: 3, landmarks: 12, alpha2: 3.0, maxDim: 0 },
  // Other ambient dimensions.
  { name: 'random2d_40_l10_a03_d2', points: randomPoints(40, 2, 3, 24680), dim: 2, landmarks: 10, alpha2: 0.3, maxDim: 2 },
  { name: 'random4d_25_l7_a1_d2',   points: randomPoints(25, 4, 2, 13579), dim: 4, landmarks: 7,  alpha2: 1.0, maxDim: 2 },
  { name: 'random1d_20_l6_a05_d1',  points: randomPoints(20, 1, 5, 11223), dim: 1, landmarks: 6,  alpha2: 0.5, maxDim: 1 },
  // Exact-tie stress: integer grid, squared distances are exact integers.
  { name: 'grid2d_25_l9_a1_d2',     points: grid2d(5, 1),                  dim: 2, landmarks: 9,  alpha2: 1.0, maxDim: 2 },
  { name: 'grid2d_36_l6_a2_d2',     points: grid2d(6, 1),                  dim: 2, landmarks: 6,  alpha2: 2.0, maxDim: 2 },
  // numLandmarks === numPoints: pins the farthest-point-sampling permutation.
  { name: 'all_landmarks_12_a1_d1', points: randomPoints(12, 3, 2, 99887), dim: 3, landmarks: 12, alpha2: 1.0, maxDim: 1 },
  { name: 'all_landmarks_12_a1_d2', points: randomPoints(12, 3, 2, 99887), dim: 3, landmarks: 12, alpha2: 1.0, maxDim: 2 },
  // numLandmarks > numPoints must clamp.
  { name: 'clamped_landmarks_8',    points: randomPoints(8, 3, 2, 44556),  dim: 3, landmarks: 50, alpha2: 1.0, maxDim: 2 },
  // Degenerate geometry.
  { name: 'collinear3d_14_l5_a1_d2', points: collinear3d(14, 55503),       dim: 3, landmarks: 5,  alpha2: 1.0, maxDim: 2 },
  { name: 'duplicate_points_10',     points: [0,0,0, 0,0,0, 1,0,0, 1,0,0, 0,1,0, 0,1,0, 1,1,0, 1,1,0, 0.5,0.5,0, 0.5,0.5,0],
                                     dim: 3, landmarks: 5, alpha2: 0.5, maxDim: 2 },
  // Tiny inputs.
  { name: 'single_point',  points: [0.5, 0.25, 0.125], dim: 3, landmarks: 1, alpha2: 1.0, maxDim: 2 },
  { name: 'two_points',    points: [0, 0, 0, 1, 1, 1], dim: 3, landmarks: 2, alpha2: 1.0, maxDim: 2 },
  { name: 'three_points',  points: [0, 0, 0, 1, 0, 0, 0, 1, 0], dim: 3, landmarks: 3, alpha2: 4.0, maxDim: 2 },
  // Large relaxation: every landmark is within reach of every witness.
  { name: 'saturated_a100_d3', points: randomPoints(20, 3, 1, 31415), dim: 3, landmarks: 6, alpha2: 100.0, maxDim: 3 },
];

const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

let out = `// GENERATED by gen_witness_fixture.mjs from the CGAL-backed WASM build.
// Oracle for the permissive (CGAL-free) weak witness complex in
// src/geom/witness_complex.hpp. Do not edit by hand.
#pragma once
#include <string>
#include <vector>

struct WitnessFixtureCase {
  std::string name;
  std::vector<double> points;  // flat, row-major, dim coords per point
  int dim;
  int num_landmarks;
  double max_alpha_square;
  int max_simplex_dimension;
  std::vector<std::vector<int>> simplices;  // vertices ascending
  std::vector<double> filtrations;          // parallel to simplices
};

inline std::vector<WitnessFixtureCase> witness_fixture_cases() {
  std::vector<WitnessFixtureCase> cases;
`;

let total = 0;
for (const c of cases) {
  let res;
  try {
    res = gudhi.computeEuclideanWitnessComplex(
      c.points, c.dim, c.landmarks, c.alpha2, c.maxDim);
  } catch (err) {
    console.log(`${c.name}: ORACLE THREW — ${err.message} (case skipped)`);
    continue;
  }
  // Canonical order: vertices ascending within a simplex, then by
  // (size, lexicographic vertices). Filtration order out of the simplex tree
  // is not part of the contract being pinned here — the set of
  // (simplex, filtration) pairs is.
  const simplices = res.simplices.map((s) => ({
    v: [...s.vertices].sort((a, b) => a - b),
    f: s.filtration,
  }));
  simplices.sort((a, b) => {
    if (a.v.length !== b.v.length) return a.v.length - b.v.length;
    for (let i = 0; i < a.v.length; i++) {
      if (a.v[i] !== b.v[i]) return a.v[i] - b.v[i];
    }
    return 0;
  });
  out += `  {\n    WitnessFixtureCase c;\n    c.name = "${c.name}";\n`;
  out += `    c.points = {${c.points.map((x) => x.toPrecision(17)).join(',')}};\n`;
  out += `    c.dim = ${c.dim};\n`;
  out += `    c.num_landmarks = ${c.landmarks};\n`;
  out += `    c.max_alpha_square = ${c.alpha2.toPrecision(17)};\n`;
  out += `    c.max_simplex_dimension = ${c.maxDim};\n`;
  out += `    c.simplices = {${simplices.map((s) => `{${s.v.join(',')}}`).join(',')}};\n`;
  out += `    c.filtrations = {${simplices.map((s) => s.f.toPrecision(17)).join(',')}};\n`;
  out += `    cases.push_back(std::move(c));\n  }\n`;
  total += simplices.length;
  console.log(`${c.name}: ${simplices.length} simplices`);
}

out += `  return cases;\n}\n`;

const here = dirname(fileURLToPath(import.meta.url));
writeFileSync(join(here, 'witness_fixture.hpp'), out);
gudhi.dispose();
console.log(`wrote witness_fixture.hpp (${total} simplices total)`);
