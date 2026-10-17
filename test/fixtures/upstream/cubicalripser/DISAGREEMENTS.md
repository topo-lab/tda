# Known disagreements

Engine code is unchanged. Every case below explicitly asserts our current output; upstream output remains in `observed.json`.

## observed-cubical-9d105e3c31ff

Input:
```json
{
  "values": [
    0.2616121342493164,
    0.2984911434141233,
    0.8142257405942803,
    0.0919159421350969,
    0.600100525965654,
    0.7285605268117946,
    0.18790107336660344
  ],
  "shape": [
    7,
    1
  ],
  "construction": "V",
  "selectedDimensions": [
    0,
    1
  ]
}
```

Upstream output:
```json
[[[0.2616121342493164, "inf"], [0.2984911434141233, "inf"], [0.8142257405942803, "inf"], [0.0919159421350969, "inf"], [0.600100525965654, "inf"], [0.7285605268117946, "inf"], [0.18790107336660344, "inf"]], []]
```

Our current output:
```json
[[[0.18790107336660344, 0.7285605268117946], [0.2616121342493164, 0.8142257405942803], [0.0919159421350969, "inf"]], [], []]
```

The singleton axis still describes one connected line of vertices. Adjacent vertices have an edge entering at their maximum. Ordinary H0 therefore has exactly one essential interval. The installed upstream wheel reports each vertex as essential for this singleton-axis shape; our output agrees with independent exact cellular F2 reduction. This is an upstream singleton-axis handling difference.

Exact independent diagrams: [[[0.18790107336660344, 0.7285605268117946], [0.2616121342493164, 0.8142257405942803], [0.0919159421350969, "inf"]], []]

## observed-cubical-ef1801f33e76

Input:
```json
{
  "values": [
    2.0,
    0.0,
    0.0,
    0.0,
    1.0,
    2.0,
    1.0
  ],
  "shape": [
    7,
    1
  ],
  "construction": "V",
  "selectedDimensions": [
    0,
    1
  ]
}
```

Upstream output:
```json
[[[2.0, "inf"], [0.0, "inf"], [0.0, "inf"], [0.0, "inf"], [1.0, "inf"], [2.0, "inf"], [1.0, "inf"]], []]
```

Our current output:
```json
[[[1, 2], [0, "inf"]], [], []]
```

The singleton axis still describes one connected line of vertices. Adjacent vertices have an edge entering at their maximum. Ordinary H0 therefore has exactly one essential interval. The installed upstream wheel reports each vertex as essential for this singleton-axis shape; our output agrees with independent exact cellular F2 reduction. This is an upstream singleton-axis handling difference.

Exact independent diagrams: [[[1.0, 2.0], [0.0, "inf"]], []]

## Round two

677 additional numerical cases; 1 new explicit disagreements. Earlier analyses and fixture records remain unchanged.


<a id="round2-zigzag-f7ec71a749db"></a>

### round2-zigzag-f7ec71a749db

The complete input, upstream output, and exact certificate are retained in `round2.json`, selected by this case ID. The test now expects the complete mathematically correct output, including H3 `[0.7873687120010922, 0.869177109819223)`. The previous recorded output and dimension selection are preserved under `before`.

The harvest adapter selected only H0–H2 (`selectedDimensions: [0, 1, 2]`), hiding H3 before comparison. Direct calls to both public `zigzagPersistence` and `cubicalPersistence` recover H3 on the unchanged engine. Independent full cellular boundary reduction over F2 also recovers the complete diagram. This was a test-adapter disagreement, not an engine disagreement; the earlier attribution to the engine was incorrect.
