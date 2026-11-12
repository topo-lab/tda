# Security

## Reporting a vulnerability

Please report security issues privately, not in a public issue:

- through GitHub's private vulnerability reporting (the repository's
  **Security** tab, **Report a vulnerability**), or
- by email to security@topolab.ai.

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
the README, "Input size limits"); an input that exhausts memory or time below those limits is
a bug, and a public issue is fine for it. The exact Wasserstein distance
(`diagramWasserstein`) builds a dense (n + 1) × (m + 1) transport problem of
n and m finite points; above 16,777,216 entries it is refused with a
`RangeError`, and below that it can still exhaust the memory of a small
device, which is reported as `TOO_LARGE` (see the Errors section of the
README).
