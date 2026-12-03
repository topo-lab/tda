# docs-site: the topolab TDA documentation

The documentation of topolab TDA (`@topolab/tda`) on Astro + Starlight, served at topolab.ai/tda/docs/ and themed to the
topolab brand: web-ui's `topolab.css` (byte-identical copy, through `@astrojs/starlight-tailwind` and Tailwind 4),
Space Grotesk and IBM Plex Mono from `@fontsource`, the outlined logo SVGs of web-ui in `src/brand/`, in a light and
a dark theme. It lives in the library repository (records decision 0013), so a change to the API and its documentation
land together.

## Content

- `src/content/docs/`: one page per file; the path is the URL. `index.md` is the Overview, the entry page;
  `getting-started.mdx` is the one Getting started of the three packages; `api/` is generated (below);
  `changelog.md` is made from the repository's `CHANGELOG.md` at every build (`src/integrations/changelog.mjs`,
  not committed).
- `src/tda-docs/nav.json`: the sidebar, in order, read by `astro.config.mjs`. An entry with a `link` (the Rust
  crate on docs.rs) is an external link.
- `src/tda-docs/examples/`: the React components a page mounts (the live example), imported as `@tda-docs/examples`.
- The language: the language switch in the header (TypeScript, Python, Rust; in the mobile menu on a phone)
  sets it for the whole site, remembered across pages and visits (localStorage `topolab-docs:language`);
  `?lang=python` (or `typescript`, `rust`; `ts`, `py`, `rs`, and `javascript`, `js` for TypeScript) opens a page in
  that language. A remembered `javascript` (the earlier name) or `all` (an earlier choice) is kept as `typescript`.
  A language tab (`<Tabs syncKey="language">`) sets it too. `src/components/Head.astro` applies it before the first
  paint, `src/styles/language.css` shows what belongs to it, `src/scripts/language.ts` changes it, and
  `src/plugins/remark-language-blocks.mjs` labels each tab's panel and adds, after tabs with no panel for Python or
  Rust, a note that links the reference entries in that language (the TypeScript panel shows).
- `python/tests/test_docs.py` runs every ``python block of the pages against the Python package;
`scripts/check_docs_rust.mjs` (repository root) builds and runs every ``rust block against `rust/tda-core`.
- Root-absolute links in the pages get the base from `src/plugins/remark-base-links.mjs`. Page conventions (the
  portable subset of Markdown, asides, links ending in `/`, `/api/` for the reference) are unchanged.

### The API reference

One reference for the three packages, `src/content/docs/api/`, written by `scripts/gen-reference.mjs`
(`npm run reference`) and committed. Each function or type has one entry, written in each language on its own
(one `.lang-text` block per language, shown for that language only): its name in that language as the heading
and anchor, its signature, its parameters, its result, its errors and the package's own text (TypeScript: the npm
documentation comment; Python: the docstring; Rust: the rustdoc summary of each crate item, linked to docs.rs).
What a language lacks is said once, at the top of its section or page, with the reason. A link to another
language's anchor lands on the entry in the language shown (`src/scripts/language.ts`). The sources:

- the npm package's TypeScript sources (the vendored package's `src/index.ts`, `src/ladder.ts`,
  `src/experimental.ts`), read with the compiler API (`scripts/reference/ts-model.mjs`);
- `src/tda-docs/reference/python.json`, the Python package's signatures and docstrings, written by
  `scripts/python_api_model.py` (repository root) from the installed package; `python/tests/test_docs.py` fails
  when it is stale;
- `src/tda-docs/reference/rust-mapping.json`, the Rust items behind each npm function, with their rustdoc paths
  (for `@topolab/tda/ladder`, `ladder` is one `{ kind: "none" }` for the whole module, or the module's functions'
  mappings by npm name); `scripts/check_docs_rust.mjs` checks every path against the crate's `cargo doc`. The
  items' declarations and documentation are read from the crate's source, `rust/tda-core/src`
  (`scripts/reference/rust-source.mjs`).

`test/unit/reference.test.ts` fails when a committed page differs from what the generator writes, and when the
npm and Python packages disagree on which functions and types exist, on a parameter's name (after case
conversion) or on a default (`scripts/reference/pair.mjs`), except the differences it lists with their reasons.
The generator also writes `src/tda-docs/reference/redirects.json`: the earlier URLs (the TypeDoc pages under
`/api/js/`, `/python/api/`, `/python/getting-started/`, `/rust/getting-started/`) and where each now is, which
`astro.config.mjs` turns into redirect pages.

The live example (`AlphaExample`) is a React island (`@astrojs/react`, `client:visible`).

`vercel.json` lists the hash of every inline script in its Content Security Policy; after changing one, build and
run `node scripts/csp-hashes.mjs` (`test/integration/csp.test.ts` fails until then).

### The header and the theme

The right of the header, after search, holds the language switch, then the theme switch
(`src/components/HeaderControls.astro`, in Starlight's ThemeSelect slot); on a phone both are in the mobile menu,
labelled (`src/components/MobileMenuFooter.astro`). `LanguageSwitch.astro` is a menu button
(`src/scripts/language-switch.ts` opens it and asks for the choice with the `topolab-docs:language` event, which
`src/scripts/language.ts` answers); `ThemeToggle.astro` is web-ui's ThemeToggle (v0.4.5): one icon button, Moon in the
light theme and Sun in the dark, named for what pressing it does. The theme is the reader's choice in localStorage
`topolab-theme` (the key every topolab site uses; absent = the system setting), put on `<html>` as topolab.css's
`dark` class (and Starlight's `data-theme`) before the first paint by `ThemeProvider.astro`, and kept current, with
the system setting and other tabs, by `src/scripts/theme.ts`. The dark theme is topolab.css's `.dark`: the Radix dark
scales on the night ground (#111113); the figures read the theme's variables, so they follow it. Code blocks, their
run bars and outputs sit on the `--code-*` surface of `src/styles/global.css` (Radix slate: light in the light theme,
night in the dark), and Expressive Code draws github-light-default or github-dark-default on it by Starlight's
`data-theme`.

The icons are inlined from `src/components/icons.ts` (`Icon.astro`), decorative (`aria-hidden`), with no request:
TypeScript, Python and Rust from Simple Icons 16.37.0 (CC0-1.0, npm `simple-icons`, `icons/<name>.svg`), in the
logos' colours (TypeScript #3178C6 with white letters, Python #3776AB and #FFD43B; Rust's one-colour mark in
`currentColor`); copy, check, chevron, moon and sun from Lucide 1.46.0 (ISC) and the Markdown icon drawn on Lucide's
grid and stroke, in `currentColor`. `MarkdownContent.astro` puts the language's icon before each language tab's
name; an unselected tab dims its name, not its icon.

The OT docs (ot repository, `docs-site/`) have the same components under the same file names; a change to one is
copied to the other.

## Build and gate

`npm run build` (Astro, Pagefind, starlight-links-validator). The base is `SITE_BASE` if set, else `/tda/docs/` for a
Vercel production build and `/` everywhere else. `npm run gate`: format check, `astro check`, build, Cypress
against `npm run preview` (port 58912).

`vendor/tda/` is the npm tarball of `@topolab/tda` 0.4.1 the site installs, as any user would, with its
PROVENANCE.json. `scripts/vendor-tda.sh --commit <sha>` rebuilds it from this repository at that commit.
