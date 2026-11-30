/**
 * RIVET input files, as parseRivetInput reads them: the examples of
 * RIVET's input data documentation, both distance-matrix forms, a
 * multicritical bifiltration, --xreverse, a FIRep, comments, blank lines
 * and commas, and the refusals, each naming its line.
 *
 * Checks:
 *  R1 the points example: the cloud, the flags, --maxdist
 *  R2 the points_fn example: the values, the cloud, --xlabel with spaces
 *     in its value, --xreverse as true
 *  R3 the metric example in both forms: the same full matrix
 *  R4 the metric_fn example: the values, the upper-triangular matrix
 *     expanded
 *  R5 one matrix line alone: a full 1 x 1 matrix for metric, a two-point
 *     space for metric_fn when the values say so
 *  R6 the bifiltration example: the simplices in the file's order, the
 *     facets as cell indices, gradeOffsets for the multicritical simplex
 *     and none when every simplex has one grade
 *  R7 the same bifiltration with a simplex's bigrades in the other order,
 *     and with --xreverse negating every grade's x (no -0)
 *  R8 the firep example: both maps as CSR arrays, lowRank
 *  R9 spaces and commas as separators, comments and blank lines ignored
 *  R10 the refusals: a TypeError for a value of the wrong kind, a
 *      RangeError for a wrong count, an index out of range or an unknown
 *      --datatype, every message naming its 1-based line
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { load } from '../dist/index.js';
import { parseRivetInput } from '../dist/rivet_input.js';

// The Rust crate reads the files (rust/tda-core/src/two_parameter/rivet.rs).
await load();

/** Element-wise equality of a typed array with the expected numbers. */
function eq(actual, expected, what) {
  assert.equal(actual.length, expected.length, `${what}: length`);
  for (let i = 0; i < expected.length; i++) {
    assert.ok(actual[i] === expected[i], `${what}[${i}]: ${actual[i]} vs ${expected[i]}`);
  }
}

/** parseRivetInput(text) must throw cls with a message matching re. */
function refuses(text, cls, re) {
  assert.throws(
    () => parseRivetInput(text),
    (e) => {
      assert.ok(e instanceof cls, `${e.name}: ${e.message}`);
      assert.match(e.message, re);
      return true;
    }
  );
}

const POINTS = `#the following flag is optional, because "points" is the default value of datatype
#however, it is not a bad idea to include the flag for readability
--datatype points

        #optional flags
--maxdist 0.5

#data
0,0
1.1,2
-2,3
`;

const POINTS_FN = `#required flag (can be given instead on the command line)
--datatype points_fn

        #optional flags
--xlabel birth time
--xreverse

        #function
        3,0.5,4

#data
0,0
1.1,2
-2,3
`;

// The documentation's metric example, in the full and the upper-triangular
// form; the second file keeps the flag of the example it continues.
const METRIC_FULL = `#required flag:
--datatype metric

        #optional flags:
--xlabel birth time
--ylabel geodesic distance

# distance matrix (symmetric matrix, with zeros on the diagonal)
0,2,3.2
2,0,1.25
3.2,1.25,0
`;

const METRIC_TRIANGULAR = `#required flag:
--datatype metric

# distance matrix (upper triangular format)
2,3.2
1.25
`;

const METRIC_FN = `#required flag:
--datatype metric_fn

        #optional flags:
--xlabel birth time
--ylabel geodesic distance

#function values
1,1.1,-2
# distance matrix, given in upper triangular format
2,3.2
1.25
`;

// The boundary of a triangle born at (0,0); the interior born at (1,0) and
// (0,1); two edges born at (1,1). From the bifiltration section.
const BIFILTRATION = `--datatype bifiltration
--xlabel time of appearance
--ylabel network distance

#data
0 ; 0 0
1 ; 0 0
2 ; 0 0
3 ; 0 0
0 1 ; 0 0
0 2 ; 0 0
1 2 ; 0 0
0 1 2 ; 0 1 1 0
1 3 ; 1 1
2 3 ; 1 1
`;

// The boundary of a triangle born at (0,0), filled in at (1,0) and (0,1):
// the portion of the chain complex for the 1st persistent homology. From
// the FIRep section.
const FIREP = `--datatype firep
--xlabel parameter 1
--ylabel parameter 2

# data
2 3 3
1 0 ; 0 1 2
0 1 ; 0 1 2
0 0 ; 1 2
0 0 ; 0 2
0 0 ; 0 1
`;

test('the points example: the cloud, the flags, --maxdist', () => {
  const r = parseRivetInput(POINTS);
  assert.equal(r.datatype, 'points');
  assert.deepEqual(r.flags, { datatype: 'points', maxdist: '0.5' });
  assert.equal(r.maxDistance, 0.5);
  assert.deepEqual(Object.keys(r).sort(), ['datatype', 'flags', 'maxDistance', 'points']);
  assert.equal(r.points.d, 2);
  eq(r.points.coords, [0, 0, 1.1, 2, -2, 3], 'coords');
});

test('the points_fn example: the values, the cloud, the flags', () => {
  const r = parseRivetInput(POINTS_FN);
  assert.equal(r.datatype, 'points_fn');
  assert.deepEqual(r.flags, { datatype: 'points_fn', xlabel: 'birth time', xreverse: true });
  assert.equal(r.maxDistance, Infinity);
  assert.deepEqual(Object.keys(r).sort(), ['datatype', 'flags', 'maxDistance', 'points', 'values']);
  eq(r.values, [3, 0.5, 4], 'values');
  assert.equal(r.points.d, 2);
  eq(r.points.coords, [0, 0, 1.1, 2, -2, 3], 'coords');
});

test('the metric example: both forms give the same matrix', () => {
  const full = parseRivetInput(METRIC_FULL);
  const triangular = parseRivetInput(METRIC_TRIANGULAR);
  assert.equal(full.datatype, 'metric');
  assert.equal(triangular.datatype, 'metric');
  assert.deepEqual(full.flags, { datatype: 'metric', xlabel: 'birth time', ylabel: 'geodesic distance' });
  eq(full.distances.distances, [0, 2, 3.2, 2, 0, 1.25, 3.2, 1.25, 0], 'full form');
  eq(triangular.distances.distances, full.distances.distances, 'triangular form');
  assert.equal(full.maxDistance, Infinity);
});

test('the metric_fn example: the values, the expanded matrix', () => {
  const r = parseRivetInput(METRIC_FN);
  assert.equal(r.datatype, 'metric_fn');
  assert.deepEqual(r.flags, { datatype: 'metric_fn', xlabel: 'birth time', ylabel: 'geodesic distance' });
  eq(r.values, [1, 1.1, -2], 'values');
  eq(r.distances.distances, [0, 2, 3.2, 2, 0, 1.25, 3.2, 1.25, 0], 'matrix');
});

test('one matrix line alone: full for metric, two points for metric_fn', () => {
  const one = parseRivetInput('--datatype metric\n0\n');
  eq(one.distances.distances, [0], '1 x 1 matrix');
  const two = parseRivetInput('--datatype metric_fn\n5,7\n2\n');
  eq(two.values, [5, 7], 'values');
  eq(two.distances.distances, [0, 2, 2, 0], '2 x 2 matrix');
});

test('the bifiltration example: cells, facets, gradeOffsets', () => {
  const r = parseRivetInput(BIFILTRATION);
  assert.equal(r.datatype, 'bifiltration');
  assert.deepEqual(r.flags, { datatype: 'bifiltration', xlabel: 'time of appearance', ylabel: 'network distance' });
  const b = r.bifiltration;
  eq(b.dims, [0, 0, 0, 0, 1, 1, 1, 2, 1, 1], 'dims');
  eq(b.offsets, [0, 0, 0, 0, 0, 2, 4, 6, 9, 11, 13], 'offsets');
  eq(b.facets, [1, 0, 2, 0, 2, 1, 6, 5, 4, 3, 1, 3, 2], 'facets');
  eq(b.gradeOffsets, [0, 1, 2, 3, 4, 5, 6, 7, 9, 10, 11], 'gradeOffsets');
  eq(
    b.grades,
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1],
    'grades'
  );
  const single = parseRivetInput('--datatype bifiltration\n0 ; 1 2\n1 ; 1 2\n0 1 ; 1 2\n');
  assert.equal(single.bifiltration.gradeOffsets, undefined);
  eq(single.bifiltration.grades, [1, 2, 1, 2, 1, 2], 'grades');
});

test('bigrades in the other order, and --xreverse', () => {
  const a = parseRivetInput(BIFILTRATION);
  const b = parseRivetInput(BIFILTRATION.replace('0 1 2 ; 0 1 1 0', '0 1 2 ; 1 0 0 1'));
  eq(b.bifiltration.dims, a.bifiltration.dims, 'dims');
  eq(b.bifiltration.facets, a.bifiltration.facets, 'facets');
  eq(b.bifiltration.gradeOffsets, a.bifiltration.gradeOffsets, 'gradeOffsets');
  eq(
    b.bifiltration.grades,
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 1, 1, 1],
    'grades'
  );
  const x = parseRivetInput(BIFILTRATION.replace('--datatype bifiltration', '--datatype bifiltration\n--xreverse'));
  eq(
    x.bifiltration.grades,
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, -1, 0, -1, 1, -1, 1],
    'grades'
  );
  for (let i = 0; i < x.bifiltration.grades.length; i++) {
    assert.ok(!Object.is(x.bifiltration.grades[i], -0), `grades[${i}] is -0`);
  }
});

test('the firep example: both maps, lowRank', () => {
  const r = parseRivetInput(FIREP);
  assert.equal(r.datatype, 'firep');
  assert.deepEqual(r.flags, { datatype: 'firep', xlabel: 'parameter 1', ylabel: 'parameter 2' });
  assert.deepEqual(Object.keys(r).sort(), ['datatype', 'firep', 'flags', 'maxDistance']);
  eq(r.firep.high.grades, [1, 0, 0, 1], 'high grades');
  eq(r.firep.high.offsets, [0, 3, 6], 'high offsets');
  eq(r.firep.high.rows, [0, 1, 2, 0, 1, 2], 'high rows');
  eq(r.firep.low.grades, [0, 0, 0, 0, 0, 0], 'low grades');
  eq(r.firep.low.offsets, [0, 2, 4, 6], 'low offsets');
  eq(r.firep.low.rows, [1, 2, 0, 2, 0, 1], 'low rows');
  assert.equal(r.firep.lowRank, 3);
});

test('spaces, commas and comments', () => {
  const r = parseRivetInput(`--datatype points

# a comment
0 0
1.1 2

-2,3
`);
  eq(r.points.coords, [0, 0, 1.1, 2, -2, 3], 'coords');
});

test('wrong kind: TypeError, naming the line', () => {
  refuses('--datatype points\n0,0\nx,3\n', TypeError, /line 3: coordinate must be a decimal number, got "x"/);
  refuses(
    '--datatype bifiltration\n0 ; 0 0\n1 2 0 0\n',
    TypeError,
    /line 3: a simplex line must be "vertices ; bigrades", got "1 2 0 0"/
  );
  refuses('--datatype\n0,0\n', TypeError, /line 1: --datatype must be followed by one of/);
  refuses('--maxdist soon\n0,0\n', TypeError, /line 1: --maxdist must be a decimal number, got "soon"/);
  refuses(
    '--datatype firep\n1 2 2\n0 0 ; 1 x\n0 0 ; 0\n0 0 ; 1\n',
    TypeError,
    /line 3: row index must be a non-negative integer, got "x"/
  );
});

test('wrong count: RangeError, naming the line', () => {
  refuses('--datatype points\n0,0\n1,2,5\n', RangeError, /line 3: point must have 2 coordinates, got 3/);
  refuses(
    '--datatype metric\n0,2,3.2\n2,0,1.25\n3.2,1.25\n',
    RangeError,
    /line 4: matrix row must have 3 entries, got 2/
  );
  refuses('--datatype metric\n2,3.2\n1.25,4,9\n', RangeError, /line 3: matrix row must have 1 entry, got 3/);
  refuses(
    '--datatype points_fn\n3,0.5,4\n0,0\n1.1,2\n',
    RangeError,
    /line 2: values must have one value per point \(2\), got length 3/
  );
  refuses(
    '--datatype metric_fn\n1,2\n2,3.2\n1.25\n',
    RangeError,
    /line 2: values must have one value per point \(3\), got length 2/
  );
  refuses(
    '--datatype firep\n2 1 1\n0 0 ; 0\n',
    RangeError,
    /line 2: firep must have 4 data lines \(the ranks, 2 of C2 and 1 of C1\), got 2/
  );
  refuses('--datatype firep\n1 1 1\n0 0 ; 0\n0 0 ; 0\n0 0 ; 0\n0 0 ; 0\n', RangeError, /line 5: firep must have 3 data lines \(the ranks, 1 of C2 and 1 of C1\), got an extra line/);
  refuses('--datatype bifiltration\n0 ; 0\n', RangeError, /line 2: bigrades must be pairs "x y", got 1 number/);
  refuses(
    '--datatype bifiltration\n0 ; 0 0\n0 ; 1 1\n',
    RangeError,
    /line 3: a simplex must be listed once, got a second line for "0"/
  );
  refuses('--datatype points\n', RangeError, /line 1: points must list at least one point, got none/);
});

test('out of range or unknown: RangeError, naming the line', () => {
  refuses(
    '--datatype bifiltration\n0 ; 0 0\n0 1 ; 0 0\n',
    RangeError,
    /line 3: the facet with vertices "1" must be listed as a simplex, got no such line/
  );
  refuses('--datatype bifiltration\n-1 ; 0 0\n', RangeError, /line 2: vertex must be a non-negative integer, got "-1"/);
  refuses(
    '--datatype firep\n1 1 2\n0 0 ; 0 2\n0 0 ; 1\n',
    RangeError,
    /line 3: row index must be below 1 \(the rank of C1\), got 2/
  );
  refuses('--datatype cloud\n0,0\n', RangeError, /line 1: --datatype must be one of/);
  refuses('--datatype bilfiltration\n0 1 ; 0 0\n', RangeError, /line 1: --datatype must be one of/);
});
