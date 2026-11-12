# Zigzag fixtures

`cases.txt` holds recorded zigzag bars for `rust/tda-core/tests/zigzag.rs`,
which checks that `tda_core::zigzag` gives the same bars in the same order,
the same values bit for bit and the same error texts.

## Contents

210 cases, 404 KB:

- 102 calls of the public API of @topolab/tda 0.3 (`zigzagPersistence`)
  that return bars: GUDHI's two documented examples, one zigzag per
  interval type of the read-back rule, a cell that comes back, ids at both
  ends of the 32-bit range, a square 2-cell, the 20- and 300-sphere with two
  cells per dimension built up and taken down (a cone of dimension 301),
  sliding-window, oscillating and insert-only Rips zigzags of jittered
  circles, and 40 random zigzags of random flag complexes and of random
  cell complexes (squares on 4-cycles, tetrahedra), with random ids and
  boundaries in random order. A zigzag with values is recorded twice:
  without its values (the `indexPairs` path) and with them; the values are
  non-decreasing with ties, non-increasing, signed zeros, infinities at both
  ends, and values near 1e300.
- 45 refusals through the API: every way an operation sequence is not a
  zigzag of cell complexes, including which
  coface a refused removal names, and every way the values are refused (a NaN, a change of
  direction, with the values spelled as `std::to_string` spells a double:
  ties to even, signed zeros, infinities, every digit of 1e300).
- 63 calls of the module's raw export with flat records the API never
  writes (60 refused, 3 accepted): records cut short, fields that are not
  32-bit integers (NaN, infinities, fractions, values past the 32-bit
  range), op_type out of range, negative dimensions, and the records it
  accepts as they are (the 32-bit ends, `-0` fields, a removal's dimension
  and boundary ignored).

Per case: the records (`records`, as `zigzagPersistence` writes them: a
removal has dimension 0 and no boundary, an operation without a value has
value 0), whether values were asked for (`call index` or `call values`), and
either the raw export's output in its own order (`indices`
[dimension, birth, death (-1: essential)] per bar and, for a values call,
`values` [dimension, birth, death] per bar) or the error (`error <class>
<message>`, as the package throws it). For an API case also the API's own
result, one `api index <d>` (`indexPairs`, Infinity for an essential bar) or
`api values <d>` (`pairs`) line per dimension; the generator checks that it
is the raw output split by dimension, and that the API and the raw export
refuse with the same text. Values that must survive bit for bit are the
shortest decimal that reads back to the same double, with `inf`, `-inf`,
`-0` and `nan` spelled out.

## Regenerating

`cases.txt` is a recording: do not edit it. Every input comes from the seeded
generator `generate.mjs`.
