# Known disagreements

Engine code is unchanged. Every case below explicitly asserts our current output; upstream output remains in `observed.json`.

## observed-cubical-69cdf0e36b18

Input:
```json
{
  "selectedDimensions": [
    0,
    1
  ],
  "reducedHomology": true,
  "infinityValues": 2.98935825,
  "values": [
    2.0,
    2.47942554,
    2.47942554,
    2.84147098,
    2.98935825,
    2.79848711,
    2.79848711,
    2.41211849,
    2.41211849,
    1.92484888
  ],
  "shape": [
    5,
    2
  ],
  "construction": "T"
}
```

Upstream output:
```json
[[], [[0.0, 2.98935825], [0.0, 2.84147098], [0.0, 2.79848711], [0.0, 2.79848711], [0.0, 2.47942554], [0.0, 2.47942554], [0.0, 2.41211849], [0.0, 2.41211849], [0.0, 2.0], [0.0, 1.92484888]]]
```

Our current output:
```json
[[[2, 2.79848711]], [], []]
```

This locally built giotto-tda 0.6.2 cubical binding returned spurious H1 intervals born at zero and omitted the finite H0 interval. The 5 by 2 top-cell grid is contractible at its maximum; a positive-valued sublevel grid has no cells at zero. Exact cellular F2 reduction gives H0 [2,2.79848711) and essential H0 [1.92484888,infinity), with no H1. After giotto reduced-H0 normalization, our output agrees. This finding is specific to the recorded source build/dependency environment; it does not establish behavior of official wheels.

Exact independent diagrams: [[[2.0, 2.79848711], [1.92484888, "inf"]], []]

## Round two

242 additional numerical cases; 2 new explicit disagreements. Earlier analyses and fixture records remain unchanged.


<a id="round2-cechPersistence-df3ba1294f11"></a>

### round2-cechPersistence-df3ba1294f11

The complete input and both outputs are retained in `round2.json`, selected by this case ID. The test asserts `ourCurrentOutput` exactly and links this analysis.

This is a precision disagreement, not evidence that the upstream binding violates its own contract. The pinned giotto-tda Čech binding instantiates `Simplex_tree_options_fast_persistence`; its pinned dependency declares `Filtration_value` as `float`. Rounded edge radii and small spurious H1 bars do not meet our 2^-44 relative comparison contract. Both planar 2D input and its zero-z 3D embedding are recorded separately.

An independent rational certificate enumerates every minimum enclosing ball through one, two or three input points, checks containment exactly, and reduces the simplicial boundary over F2 using exact squared-radius ordering. `exactCertificate.squaredRadii` stores every rational value. `exactReference` is the square-root conversion of the resulting diagram and is also checked at 2^-44 relative. Our output agrees with this mathematical reference; the float32 upstream diagram differs at that precision.

The true positive H1 intervals are approximately `[[0.267462074937768,0.28740870821755676],[0.4006594263885022,0.4006713459821276],[0.3454695795640462,0.4147375821153806]]`. Full H0 and H1 upstream and current arrays are in the fixture.


<a id="round2-cechPersistence-c7f2b8c5d3bd"></a>

### round2-cechPersistence-c7f2b8c5d3bd

The complete input and both outputs are retained in `round2.json`, selected by this case ID. The test asserts `ourCurrentOutput` exactly and links this analysis.

This is a precision disagreement, not evidence that the upstream binding violates its own contract. The pinned giotto-tda Čech binding instantiates `Simplex_tree_options_fast_persistence`; its pinned dependency declares `Filtration_value` as `float`. Rounded edge radii and small spurious H1 bars do not meet our 2^-44 relative comparison contract. Both planar 2D input and its zero-z 3D embedding are recorded separately.

An independent rational certificate enumerates every minimum enclosing ball through one, two or three input points, checks containment exactly, and reduces the simplicial boundary over F2 using exact squared-radius ordering. `exactCertificate.squaredRadii` stores every rational value. `exactReference` is the square-root conversion of the resulting diagram and is also checked at 2^-44 relative. Our output agrees with this mathematical reference; the float32 upstream diagram differs at that precision.

The true positive H1 intervals are approximately `[[0.267462074937768,0.28740870821755676],[0.4006594263885022,0.4006713459821276],[0.3454695795640462,0.4147375821153806]]`. Full H0 and H1 upstream and current arrays are in the fixture.
