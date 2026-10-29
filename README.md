# tda-docs-starlight

The documentation of `@topolab/tda-wasm` on Astro + Starlight, themed to the topolab brand: web-ui's
`topolab.css` (byte-identical copy, through `@astrojs/starlight-tailwind` and Tailwind 4), Space Grotesk and
IBM Plex Mono from `@fontsource`, the outlined logo SVGs of web-ui in `src/brand/`, light theme only. Built to
compare with `products/tda-site`, which renders the same content on the house stack.

## Content

The pages come from the shared folder `../tda-docs-content` (`$TDA_DOCS_CONTENT`):

- `npm run content:sync` (run by `predev` and `prebuild`) copies `pages/` into `src/content/docs/`, and
  `examples/` and `nav.json` into `src/tda-docs/`; without the source folder the committed copy is used.
  `src/content/docs/index.mdx` (the splash page) and `src/content/docs/api/` belong to this site.
- `npm run content:check` fails when the copy differs from the source. Edit the source, never the copy.
- The sidebar is built from `nav.json` in `astro.config.mjs`; root-absolute links of the content get the base
  from `src/plugins/remark-base-links.mjs`.

The API reference is generated at build time by starlight-typedoc (TypeDoc + typedoc-plugin-markdown) from
the vendored package's entry points (`src/index.ts`, `src/ladder.ts`, `src/experimental.ts`) into
`src/content/docs/api/` (not committed). `typedoc-core-module.mjs` names the root entry point's module
`core`: its file name, `index`, would put its pages at a path Starlight reads as `/api/`.

The live example (`AlphaExample`) is a React island (`@astrojs/react`, `client:visible`).

## Build and gate

`npm run build` (Astro, Pagefind, starlight-links-validator). The base is `SITE_BASE` if set, else `/tda/docs/` for a
Vercel production build and `/` everywhere else. `npm run gate`: content check, `astro check`, build, Cypress
against `npm run preview` (port 58912).

`vendor/tda-wasm/` is the same npm tarball of `@topolab/tda-wasm` 0.3.0 as tda-site's, with its
PROVENANCE.json.
