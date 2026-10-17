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
