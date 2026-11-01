# Disagreements: persim

## 1. `duplicate_bars` (`PersLandscapeExact` with duplicate persistence diagram pairs)

### Input
- Diagram: `[[1.0, 5.0], [1.0, 5.0], [3.0, 6.0]]`
- Evaluation grid: `[1.0, 3.0, 4.0, 4.5, 5.0, 6.0]`
- Landscape layers: 3

### Upstream Output (`persim.landscapes.PersLandscapeExact`)
- $\lambda_1$: `[0.0, 2.0, 1.0, 1.5, 1.0, 0.0]`
- $\lambda_2$: `[0.0, 2.0, 1.0, 1.5, 1.0, 0.0]`  *(disagrees at t=4.5: asserts 1.5)*
- $\lambda_3$: `[0.0, 0.0, 1.0, 0.5, 0.0, 0.0]`

### Our Output (`tda.persistenceLandscape`)
- $\lambda_1$: `[0.0, 2.0, 1.0, 1.5, 1.0, 0.0]`
- $\lambda_2$: `[0.0, 2.0, 1.0, 0.5, 0.0, 0.0]`  *(matches definition: 0.5)*
- $\lambda_3$: `[0.0, 0.0, 1.0, 0.5, 0.0, 0.0]`

### Mathematical Analysis
According to the mathematical definition of persistence landscapes (Bubenik 2015, *Statistical Topological Data Analysis using Persistence Landscapes*, JMLR 16, Definition 1):
For a persistence diagram $D = \{(b_i, d_i)\}$, the triangular tent function of each pair is:
$$f_{(b_i, d_i)}(t) = \max\{0, \min(t - b_i, d_i - t)\}$$
The $k$-th landscape $\lambda_k(t)$ is defined pointwise as the $k$-th largest value of the multiset $\{f_{(b_i, d_i)}(t)\}$.

At evaluation point $t = 4.5$:
- For pair 1 $(1, 5)$: $f_{(1, 5)}(4.5) = \max(0, \min(3.5, 0.5)) = 0.5$.
- For pair 2 $(1, 5)$: $f_{(1, 5)}(4.5) = \max(0, \min(3.5, 0.5)) = 0.5$.
- For pair 3 $(3, 6)$: $f_{(3, 6)}(4.5) = \max(0, \min(1.5, 1.5)) = 1.5$.

The multiset of values at $t = 4.5$ is $\{1.5, 0.5, 0.5\}$.
- 1st largest: $\lambda_1(4.5) = 1.5$.
- 2nd largest: $\lambda_2(4.5) = 0.5$.
- 3rd largest: $\lambda_3(4.5) = 0.5$.

Only **one** pair ($(3, 6)$) achieves a height $> 0.5$ at $t = 4.5$. It is impossible for both $\lambda_1(4.5)$ and $\lambda_2(4.5)$ to equal $1.5$.

### Root Cause in Upstream Code
In `persim/landscapes/exact.py` line 301-303:
```python
# for duplicates, add another copy of the last computed lambda
for _ in range(duplicate):
    L.append(L[-1])
    landscape_idx += 1
```
When `duplicate > 0`, persim simply duplicates the entire critical-pair piecewise-linear curve `L[-1]`. However, `L[-1]` incorporates future non-duplicate bars that appeared in layer 1 (here, $(3, 6)$). Duplicating the entire layer erroneously copies subsequent unique bars into lower layers.

Therefore, topolab TDA correctly matches the mathematical definition.


## observed-landscape-94f0d9fb71e7

Input:
```json
{
  "pairs": [
    [
      1,
      5
    ],
    [
      1,
      5
    ],
    [
      3,
      6
    ]
  ],
  "grid": [
    1.0,
    2.0,
    3.0,
    3.5,
    4.0,
    4.25,
    4.5,
    4.75,
    5.0,
    5.5,
    6.0
  ],
  "layers": 3
}
```

Upstream output:
```json
[[0.0, 1.0, 2.0, 1.5, 1.0, 1.25, 1.5, 1.25, 1.0, 0.5, 0.0], [0.0, 1.0, 2.0, 1.5, 1.0, 1.25, 1.5, 1.25, 1.0, 0.5, 0.0], [0.0, 0.0, 0.0, 0.5, 1.0, 0.75, 0.5, 0.25, 0.0, 0.0, 0.0]]
```

Our current output:
```json
[[0, 1, 2, 1.5, 1, 1.25, 1.5, 1.25, 1, 0.5, 0], [0, 1, 2, 1.5, 1, 0.75, 0.5, 0.25, 0, 0, 0], [0, 0, 0, 0.5, 1, 0.75, 0.5, 0.25, 0, 0, 0]]
```

Duplicate bars: the kth landscape is the kth largest of the tent values max(0,min(t-b,d-t)), counting multiplicity. Fraction evaluation of every grid point gives the certificate below and agrees with our current output. Persim duplicates a previous critical curve and is incorrect on the overlapping tail.

{
  "pointwiseTentOrderStatistics": [
    [
      "0",
      "1",
      "2",
      "3/2",
      "1",
      "5/4",
      "3/2",
      "5/4",
      "1",
      "1/2",
      "0"
    ],
    [
      "0",
      "1",
      "2",
      "3/2",
      "1",
      "3/4",
      "1/2",
      "1/4",
      "0",
      "0",
      "0"
    ],
    [
      "0",
      "0",
      "0",
      "1/2",
      "1",
      "3/4",
      "1/2",
      "1/4",
      "0",
      "0",
      "0"
    ]
  ]
}

## Round two

465 additional numerical cases; 0 new explicit disagreements. Earlier analyses and fixture records remain unchanged.
