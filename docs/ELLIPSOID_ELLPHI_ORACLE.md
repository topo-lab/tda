# Ellipsoid oracles — `t-uda/ellphi` (MIT) integration

`rust/tda-core/tests/fixtures/ellipsoid/gen_ellipsoid_fixture.py` (in
test/native until 2026-10-16) evaluates `t-uda/ellphi` (commit
`303f7966e1749b5bd36fb0906b68049fb08d6aaa`, release 0.1.2, MIT licence,
Copyright 2025 Tomoki Uda) as an independent numerical oracle for the
ellipsoidal Čech and Rips-type ellipsoid complex birth radii (`arXiv:2606.01548`,
Giunti-Hill-Ye).

This integration is deliberate and documented:
- `ellphi` is MIT-licensed; it may be installed from PyPI (`pip install
  ellphi==0.1.2`) into a throwaway virtualenv and called out-of-tree by the
  fixture generator.
- It is NOT vendored, NOT linked into the WASM, and NOT redistributed in the
  package.
- It provides an independent second opinion (agreement to ~1.4e-13 relative over
  2232 fixture edges) distinct from `a-zeg/ellipsoids` (unlicensed, reference
  code only, not vendored) and from the paper's printed values.
- The fixture policy (`REFERENCES.md` §c, `WASM_HONESTY.md` Ellipsoid oracles)
  treats `ellphi` as the tightest external numerical check; `a-zeg/ellipsoids`
  provides the reference implementation agreement within its own 1e-3 bisection
  tolerance.

Usage (optional, no runtime dependency):
```bash
python -m venv .venv && . .venv/bin/activate
pip install numpy scipy scikit-learn gudhi 'ellphi==0.1.2'
python rust/tda-core/tests/fixtures/ellipsoid/gen_ellipsoid_fixture.py
```

The `gen_ellipsoid_fixture.py` script uses `ELLIPSOIDS_REPO` (optional) to
run the unlicensed `a-zeg/ellipsoids` as Oracle A, and always runs `ellphi`
as Oracle C.
