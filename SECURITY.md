# Security

## Reporting a vulnerability

Please report security issues privately, not in a public issue:

- through GitHub's private vulnerability reporting (the repository's
  **Security** tab, **Report a vulnerability**), or
- by email to security@topolab.app.

Include what you ran (the input, or a script that builds it), what happened,
and the commit you built. We will acknowledge the report and keep you informed
while we work on it.

## Supported versions

There is no release yet: only the `main` branch is supported, and fixes land
there.

## What counts

The package runs on the caller's machine, in the browser, a worker or Node.
Reports we treat as security issues include memory-safety faults in the
WebAssembly modules (the main module and the ladder engine, both Rust)
reachable from the public API, input that makes the wrapper or module read or write outside the data it was given, and
anything in the build or CI that could put code into `dist/` that is not
built from this repository.

Inputs above the documented limits are refused with an error (for example a
Rips complex above 2^25 simplices, refused as `input too large`; see
WASM_HONESTY.md); an input that exhausts memory or time below those limits is
a bug, and a public issue is fine for it. One documented exception: the exact
Wasserstein distance (`diagramWasserstein`) has no size limit. It builds the
dense (n + 1) × (m + 1) transport problem of n and m finite points, so a very
large problem is attempted and may exhaust memory (WASM_HONESTY.md, row
"Wasserstein: size limit").
