# GUDHI disagreements

## delaunayCech-001

Source: `src/python/test/test_delaunay_complex.py::test_infinite_threshold`,
GUDHI 3.13.0 release commit `5dbe510bed5d8d700ec7243fd915769fb67964a2`.
The values below have already been converted from squared radii to radii.

Input:
```json
{
  "points": [
    [
      0,
      0
    ],
    [
      1,
      0
    ],
    [
      0,
      1
    ],
    [
      1,
      1
    ]
  ],
  "maxRadius": "inf"
}
```
GUDHI output (simplex, radius):
```json
[
  [
    [
      0
    ],
    0.0
  ],
  [
    [
      1
    ],
    0.0
  ],
  [
    [
      2
    ],
    0.0
  ],
  [
    [
      3
    ],
    0.0
  ],
  [
    [
      0,
      1
    ],
    0.5
  ],
  [
    [
      0,
      2
    ],
    0.5
  ],
  [
    [
      1,
      3
    ],
    0.5
  ],
  [
    [
      2,
      3
    ],
    0.5
  ],
  [
    [
      1,
      2
    ],
    0.7071067811865476
  ],
  [
    [
      0,
      1,
      2
    ],
    0.7071067811865476
  ],
  [
    [
      1,
      2,
      3
    ],
    0.7071067811865476
  ]
]
```
Our current output (simplex, radius):
```json
[
  [
    [
      0,
      1,
      3
    ],
    0.7071067811865476
  ],
  [
    [
      0,
      1
    ],
    0.5
  ],
  [
    [
      0,
      2,
      3
    ],
    0.7071067811865476
  ],
  [
    [
      0,
      2
    ],
    0.5
  ],
  [
    [
      0,
      3
    ],
    0.7071067811865476
  ],
  [
    [
      0
    ],
    0
  ],
  [
    [
      1,
      3
    ],
    0.5
  ],
  [
    [
      1
    ],
    0
  ],
  [
    [
      2,
      3
    ],
    0.5
  ],
  [
    [
      2
    ],
    0
  ],
  [
    [
      3
    ],
    0
  ]
]
```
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
