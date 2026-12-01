# docs-site: the topolab TDA documentation

The documentation of topolab TDA (`@topolab/tda`) on Astro + Starlight, served at topolab.ai/tda/docs/ and themed to the
topolab brand: web-ui's `topolab.css` (byte-identical copy, through `@astrojs/starlight-tailwind` and Tailwind 4),
Space Grotesk and IBM Plex Mono from `@fontsource`, the outlined logo SVGs of web-ui in `src/brand/`, light theme
only. It lives in the library repository (records decision 0013), so a change to the API and its documentation
land together.

## Content

- `src/content/docs/`: one page per file; the path is the URL. `index.md` is the Overview, the entry page;
  `getting-started.mdx` is the one Getting started of the three packages; `api/` is generated (below);
  `changelog.md` is made from the repository's `CHANGELOG.md` at every build (`src/integrations/changelog.mjs`,
  not committed).
- `src/tda-docs/nav.json`: the sidebar, in order, read by `astro.config.mjs`. An entry with a `link` (the Rust
  crate on docs.rs) is an external link.
- `src/tda-docs/examples/`: the React components a page mounts (the live example), imported as `@tda-docs/examples`.
- The language: a picker beside every page title (JavaScript, Python, Rust, All) sets it for the whole site,
  remembered across pages and visits; `?lang=python` (or `javascript`, `rust`, `all`) opens a page in that
  language. A language tab (`<Tabs syncKey="language">`) sets it too. `src/components/Head.astro` applies it before
  the first paint, `src/styles/language.css` shows what belongs to it, `src/scripts/language.ts` changes it, and
  `src/plugins/remark-language-blocks.mjs` labels each tab's panel (shown stacked under All) and adds, after tabs
  with no panel for Python or Rust, a note that links the reference entries in that language (the JavaScript
  panel shows).
- `python/tests/test_docs.py` runs every ``python block of the pages against the Python package;
`scripts/check_docs_rust.mjs` (repository root) builds and runs every ``rust block against `rust/tda-core`.
- Root-absolute links in the pages get the base from `src/plugins/remark-base-links.mjs`. Page conventions (the
  portable subset of Markdown, asides, links ending in `/`, `/api/` for the reference) are unchanged.

### The API reference

One reference for the three packages, `src/content/docs/api/`, written by `scripts/gen-reference.mjs`
(`npm run reference`) and committed. Each function or type has one entry: its signature in each language, its
text (the npm documentation comment in JavaScript and Rust, the docstring in Python), its parameters with their
names and defaults in each language, its result, its errors and its references. The sources:

- the npm package's TypeScript sources (the vendored package's `src/index.ts`, `src/ladder.ts`,
  `src/experimental.ts`), read with the compiler API (`scripts/reference/ts-model.mjs`);
- `src/tda-docs/reference/python.json`, the Python package's signatures and docstrings, written by
  `scripts/python_api_model.py` (repository root) from the installed package; `python/tests/test_docs.py` fails
  when it is stale;
- `src/tda-docs/reference/rust-mapping.json`, the Rust items behind each npm function, with their rustdoc paths;
  `scripts/check_docs_rust.mjs` checks every path against the crate's `cargo doc`.

`test/unit/reference.test.ts` fails when a committed page differs from what the generator writes, and when the
npm and Python packages disagree on which functions and types exist, on a parameter's name (after case
conversion) or on a default (`scripts/reference/pair.mjs`), except the differences it lists with their reasons.
The generator also writes `src/tda-docs/reference/redirects.json`: the earlier URLs (the TypeDoc pages under
`/api/js/`, `/python/api/`, `/python/getting-started/`, `/rust/getting-started/`) and where each now is, which
`astro.config.mjs` turns into redirect pages.

The live example (`AlphaExample`) is a React island (`@astrojs/react`, `client:visible`).

`vercel.json` lists the hash of every inline script in its Content Security Policy; after changing one, build and
run `node scripts/csp-hashes.mjs` (`test/integration/csp.test.ts` fails until then).

## Build and gate

`npm run build` (Astro, Pagefind, starlight-links-validator). The base is `SITE_BASE` if set, else `/tda/docs/` for a
Vercel production build and `/` everywhere else. `npm run gate`: format check, `astro check`, build, Cypress
against `npm run preview` (port 58912).

`vendor/tda/` is the npm tarball of `@topolab/tda` 0.4.0 the site installs, as any user would, with its
PROVENANCE.json. `scripts/vendor-tda.sh --commit <sha>` rebuilds it from this repository at that commit.
