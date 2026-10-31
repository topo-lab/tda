# docs-site: the tda-wasm documentation

The documentation of `@topolab/tda-wasm` on Astro + Starlight, served at topolab.ai/tda/docs/ and themed to the
topolab brand: web-ui's `topolab.css` (byte-identical copy, through `@astrojs/starlight-tailwind` and Tailwind 4),
Space Grotesk and IBM Plex Mono from `@fontsource`, the outlined logo SVGs of web-ui in `src/brand/`, light theme
only. It lives in the library repository (records decision 0013), so a change to the API and its documentation
land together; it was the separate repositories topo-lab/tda-docs (site) and topo-lab/tda-docs-content (pages)
until 2026-11-01. This site's history came along; the pages' earlier history is in the archived tda-docs-content.

## Content

- `src/content/docs/`: one page per file; the path is the URL. `index.mdx` is the splash page; `api/` is generated.
- `src/tda-docs/nav.json`: the sidebar, in order, read by `astro.config.mjs`.
- `src/tda-docs/examples/`: the React components a page mounts (the live example), imported as `@tda-docs/examples`.
- Root-absolute links in the pages get the base from `src/plugins/remark-base-links.mjs`. Page conventions (the
  portable subset of Markdown, asides, links ending in `/`, `/api/js/` for the reference) are unchanged.

The API reference is generated at build time by starlight-typedoc (TypeDoc + typedoc-plugin-markdown) from
the vendored package's entry points (`src/index.ts`, `src/ladder.ts`, `src/experimental.ts`) into
`src/content/docs/api/` (not committed). `typedoc-core-module.mjs` names the root entry point's module
`core`: its file name, `index`, would put its pages at a path Starlight reads as `/api/`.

The live example (`AlphaExample`) is a React island (`@astrojs/react`, `client:visible`).

## Build and gate

`npm run build` (Astro, Pagefind, starlight-links-validator). The base is `SITE_BASE` if set, else `/tda/docs/` for a
Vercel production build and `/` everywhere else. `npm run gate`: format check, `astro check`, build, Cypress
against `npm run preview` (port 58912).

`vendor/tda-wasm/` is the npm tarball of `@topolab/tda-wasm` 0.3.0 the site installs, as any user would, with its
PROVENANCE.json. `scripts/vendor-tda-wasm.sh --commit <sha>` rebuilds it from this repository at that commit.
