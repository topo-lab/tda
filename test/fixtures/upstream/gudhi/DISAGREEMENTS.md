# GUDHI disagreements

## delaunayCech-001

Source: `src/python/test/test_delaunay_complex.py::test_infinite_threshold`,
GUDHI 3.13.0 release commit `5dbe510bed5d8d700ec7243fd915769fb67964a2`.
The values below have already been converted from squared radii to radii.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output (simplex, radius):
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output (simplex, radius):
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Exact analysis: the four integer points lie on the circle with centre
(1/2, 1/2), squared radius 1/2. Both diagonals have squared length 2.
Every boundary edge has minimum enclosing radius 1/2; either diagonal and
its two right triangles have minimum enclosing radius sqrt(1/2).
GUDHI selects diagonal {1,2}; our symbolic tie policy selects {0,3}.
Both satisfy the mathematical definition of a Delaunay triangulation and
its Delaunay–Čech filtration. Neither is mathematically wrong. Their
persistence diagrams agree exactly. The regression test pins our entire
current complex and separately checks this diagram equivalence. It does
not silently discard the simplex discrepancy or widen a tolerance.

## alpha-015

Source: `src/Alpha_complex/test/Alpha_complex_unit_test.cpp::Alpha_complex_with_duplicated_points`.

The exact duplicated coordinates are points 7=0 and 8=1. GUDHI retains labels 7 and 8; our deterministic deduplication retains 0 and 1. Relabelling each vertex to the first index with identical coordinates makes the entire complexes, equal in combinatorics and within 2^-44 relative for every squared radius. This is a vertex-identity convention difference, not a geometric error. Both represent the same unweighted alpha filtration. For triangle {4,5,6} and its propagated edge {4,6}, the exact circumcentre is (121/26,391/26) and the squared radius is 7685/338 (correctly rounded 22.736686390532544); ours and GUDHI differ by one rounding step within contract. The original C++ assertion of seven vertices also passes.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-092

Source: `src/Bottleneck_distance/test/bottleneck_unit_test.cpp::bottleneck_simple_test`.

The exact bottleneck optimum for the recorded binary64 coordinates is 108930815987023/281474976710656. An independent rational threshold check on the augmented bipartite graph finds a perfect matching at this value and none strictly below it. Its correctly rounded binary64 value is 0.3869999999999969. Our output is correctly rounded; GUDHI's is not. The discrepancy is floating evaluation of diagonal/critical distances, not different input diagrams. Exact rational coordinates, not intended decimal real numbers, define this certificate.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-102

Source: `data/persistence_diagram/first.pers::finite-subdiagram-to-empty`.

The exact bottleneck optimum for the recorded binary64 coordinates is 2476979795053773/1125899906842624. An independent rational threshold check on the augmented bipartite graph finds a perfect matching at this value and none strictly below it. Its correctly rounded binary64 value is 2.2. Our output is correctly rounded; GUDHI's is not. The discrepancy is floating evaluation of diagonal/critical distances, not different input diagrams. Exact rational coordinates, not intended decimal real numbers, define this certificate.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-103

Source: `data/persistence_diagram/second.pers::finite-subdiagram-to-empty`.

The exact bottleneck optimum for the recorded binary64 coordinates is 2589569785738035/1125899906842624. An independent rational threshold check on the augmented bipartite graph finds a perfect matching at this value and none strictly below it. Its correctly rounded binary64 value is 2.3. Our output is correctly rounded; GUDHI's is not. The discrepancy is floating evaluation of diagonal/critical distances, not different input diagrams. Exact rational coordinates, not intended decimal real numbers, define this certificate.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-104

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-36`.

The exact bottleneck optimum for the recorded binary64 coordinates is 175755706350515277/18446744073709551616. An independent rational threshold check on the augmented bipartite graph finds a perfect matching at this value and none strictly below it. Its correctly rounded binary64 value is 0.00952773593259765. Our output is correctly rounded; GUDHI's is not. The discrepancy is floating evaluation of diagonal/critical distances, not different input diagrams. Exact rational coordinates, not intended decimal real numbers, define this certificate.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-112

Source: `src/Persistence_representations/test/persistence_intervals_with_distances_test.cpp::check_bottleneck_distances_computation`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 14016761058665749/36028797018963968. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.38904327144999995. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-139

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-140

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-142

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-143

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-144

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-153

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-157

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-158

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-163

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-165

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-185

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-186

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-188

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-189

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-190

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-191

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-192

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-194

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-195

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-198

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-202

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-203

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-204

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-205

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-207

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-209

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-210

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-211

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-212

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-213

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-214

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-215

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-216

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-218

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-219

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-223

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-224

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-225

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-226

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-228

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-229

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 77896815629231989/36893488147419103232. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002111397418372903. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-248

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-249

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-250

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-251

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-252

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-254

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-255

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-256

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-258

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-261

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-262

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-263

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-264

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-265

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-266

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-268

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-285

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-286

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2704471305969893/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005864387330714535. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-309

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-313

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-328

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2704471305969893/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005864387330714535. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-329

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2704471305969893/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005864387330714535. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-439

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-441

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-442

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-443

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 77896815629231989/36893488147419103232. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002111397418372903. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-444

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-447

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-448

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2704471305969893/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005864387330714535. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-468

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-470

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-491

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-493

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-494

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-496

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-499

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-543

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-545

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-546

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-548

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-551

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-552

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2704471305969893/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005864387330714535. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-571

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-572

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-573

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 77896815629231989/36893488147419103232. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002111397418372903. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-574

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-575

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 12107461514514309/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0026253872154642097. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-589

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 12107461514514309/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0026253872154642097. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-597

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-598

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-600

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-623

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-624

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-626

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-650

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-675

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-676

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-678

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-699

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-701

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-702

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-704

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-707

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-708

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2704471305969893/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005864387330714535. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-720

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2309525803858205/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005007985787908794. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-728

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-754

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-756

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-779

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-782

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-848

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 12107461514514309/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0026253872154642097. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-861

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 12107461514514309/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0026253872154642097. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-908

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-910

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-912

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-918

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-936

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-938

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-940

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-941

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-942

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-943

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-945

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-946

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-949

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-950

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-951

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-952

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-954

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-955

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-956

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-957

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-958

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-959

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-960

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-961

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-962

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-964

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 77896815629231989/36893488147419103232. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002111397418372903. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-969

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 77896815629231989/36893488147419103232. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002111397418372903. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-978

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-979

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-980

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-982

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-983

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-984

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-985

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-987

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-988

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-990

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-991

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-997

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 12107461514514309/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0026253872154642097. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1020

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2704471305969893/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005864387330714535. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1024

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2704471305969893/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005864387330714535. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1030

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2704471305969893/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005864387330714535. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1080

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1082

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1084

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1091

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1096

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1097

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1099

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1100

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1101

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52312182158283259/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0028358490771734075. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1118

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1119

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1121

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1148

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1173

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 93077466349154757/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.005045739561260001. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1196

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1199

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1200

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1202

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1283

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1296

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 12107461514514309/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0026253872154642097. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1304

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1307

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1308

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1310

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1314

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2704471305969893/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005864387330714535. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1329

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2309525803858205/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005007985787908794. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1331

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 52191110456711139/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.002829285767079857. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1334

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1335

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1337

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1341

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 2704471305969893/4611686018427387904. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.0005864387330714535. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1361

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1362

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1364

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1388

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 74582045871026439/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.00808620161617804. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1389

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 61106345298054883/9223372036854775808. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.006625163232480049. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1391

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## bottleneck-1418

Source: `tutorials/Tuto-GUDHI-representations.ipynb::cell-47`.

The exact bottleneck optimum for the recorded binary64 input coordinates is 195210095731202989/18446744073709551616. An independent augmented bipartite graph, evaluated with rational edge and diagonal costs, has a perfect matching at that threshold and none strictly below it. Its correctly rounded binary64 value is 0.010582360494143678. Our result is correctly rounded; GUDHI differs through floating evaluation of critical costs. This is an arithmetic discrepancy for these coordinates, not a difference in diagram definitions. The original approximate upstream call is also retained in the observation record; expected below is the separately executed e=0 GUDHI result.

Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI exact-mode output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Independent exact certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-038

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-040

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-043

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-047

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-050

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-056

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-061

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-064

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-065

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-069

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-074

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-086

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-087

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-089

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-095

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-096

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-098

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-100

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-106

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-108

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-121

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).

## alpha-129

Source: `tutorials/Tuto-GUDHI-Expected-persistence-diagrams.ipynb::cell-19`.

The recorded cloud contains exactly repeated binary64 coordinates. The table below maps each repeated label to the first label with exactly identical coordinates, with no numerical tolerance. Applying this map to every simplex makes the entire simplex sets identical; every squared radius then agrees under the 2^-44 relative contract (exact zero). GUDHI and our builder choose different representatives of the same geometric vertex. Both satisfy the mathematical alpha-complex definition on the set of distinct points. This is the same label convention issue as alpha-015, rather than a triangulation or geometry error. The full current labeled output is pinned so either convention changing will be noticed.

Exact duplicate-coordinate certificate:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Input:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
GUDHI output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
Our current output:
Inputs and both complete outputs: see the case with this section ID in the gzip case shards (decoded by upstream_gudhi.test.mjs).
