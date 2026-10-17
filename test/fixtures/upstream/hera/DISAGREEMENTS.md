# Known disagreements

No disagreement identified in the converted cases. This does not establish agreement for unconverted sources.

## Round two

793 additional numerical cases; 1 new explicit disagreements. Earlier analyses and fixture records remain unchanged.


<a id="round2-wasserstein-eb4865a97982"></a>

### round2-wasserstein-eb4865a97982

The complete input and both outputs are retained in `round2.json`, selected by this case ID. The test asserts `ourCurrentOutput` exactly and links this analysis.

The input has one essential interval in diagram A and two in diagram B. Finite diagonal points cannot absorb an essential interval at finite cost. Therefore every order-2 Wasserstein matching has infinite cost. Our output is `inf`; the pinned Hera CLI returns `0`. Our result matches the mathematical definition. This conclusion uses exact cardinality, with no floating-point tolerance.

Input: A = `[[1,2],[2,"inf"]]`, B = `[[1.1,2.2],[4,"inf"],[4,"inf"]]`, order = 2, internal p = infinity. Upstream output: `0`. Our output: `"inf"`.
