// @ts-check
import fs from "node:fs";
import path from "node:path";
import { defineConfig } from "astro/config";
import starlight from "@astrojs/starlight";
import react from "@astrojs/react";
import tailwindcss from "@tailwindcss/vite";
import starlightTypeDoc, { typeDocSidebarGroup } from "starlight-typedoc";
import starlightLinksValidator from "starlight-links-validator";
import { remarkBaseLinks } from "./src/plugins/remark-base-links.mjs";
import { remarkCitations } from "./src/plugins/remark-citations.mjs";
import { mainSkipTarget } from "./src/integrations/main-skip-target.mjs";
import { liveExamples } from "./src/integrations/live-examples.mjs";

/**
 * The site base: SITE_BASE if set; otherwise /tda/docs/ for a Vercel production build
 * (https://topolab.ai/tda/docs/, docs/URL_HIERARCHY.md in topolab-site) and / everywhere else (dev, local
 * preview, Vercel previews).
 */
const BASE = process.env.SITE_BASE ?? (process.env.VERCEL_ENV === "production" ? "/tda/docs/" : "/");
const PKG = "./node_modules/@topolab/tda/src";

/**
 * The sidebar: nav.json of the shared content, with the API reference group starlight-typedoc generates; an
 * entry with a `link` (the Rust reference on docs.rs) is an external link.
 */
const nav = JSON.parse(fs.readFileSync(path.resolve("src/tda-docs/nav.json"), "utf8"));
/** @param {any} entry */
const toSidebar = (entry) =>
  entry.slug === "api"
    ? typeDocSidebarGroup
    : entry.items
      ? { label: entry.label, items: entry.items.map(toSidebar) }
      : entry.link
        ? { label: entry.label, link: entry.link }
        : { label: entry.label, slug: entry.slug };

export default defineConfig({
  site: "https://topolab.ai",
  base: BASE,
  trailingSlash: "always",
  server: { port: 58911 },
  markdown: {
    remarkPlugins: [
      remarkCitations({ bibliography: path.resolve("src/content/docs/references.md") }),
      remarkBaseLinks({ base: BASE }),
    ],
  },
  integrations: [
    mainSkipTarget(),
    starlight({
      title: "topolab TDA",
      description:
        "Documentation of topolab TDA: filtered complexes, persistent homology, zigzag persistence and exact diagram distances, in Rust, for JavaScript (WebAssembly), Python and Rust.",
      favicon: "/favicon.svg",
      /**
       * Search ranks a title match through the concept and symbol fields Head.astro writes, not through
       * Pagefind's title field (which favours a camelCase API title over the guide of the same name).
       * Measured on the built index (10 queries per site): concept queries list the guide first, exact
       * symbol queries the API page; the other weights stay at Starlight's defaults.
       */
      lastUpdated: true,
      pagefind: { ranking: { metaWeights: { title: 0, concept: 10, symbol: 5 } } },
      customCss: ["./src/styles/global.css"],
      components: {
        Head: "./src/components/Head.astro",
        SkipLink: "./src/components/SkipLink.astro",
        Sidebar: "./src/components/Sidebar.astro",
        SiteTitle: "./src/components/SiteTitle.astro",
        ThemeProvider: "./src/components/ThemeProvider.astro",
        ThemeSelect: "./src/components/ThemeSelect.astro",
        Footer: "./src/components/Footer.astro",
        TwoColumnContent: "./src/components/TwoColumnContent.astro",
        PageTitle: "./src/components/PageTitle.astro",
      },
      expressiveCode: {
        themes: ["github-dark-default"],
        // The same code surface as the OT docs (ot-wasm/docs-site/astro.config.mjs).
        styleOverrides: {
          borderRadius: "0",
          borderColor: "var(--night-line)",
          borderWidth: "0.5px",
          codeBackground: "var(--night)",
          codeFontFamily: "var(--font-mono)",
          codeFontSize: "var(--text-label)",
          codeLineHeight: "1.9",
          uiFontFamily: "var(--font-mono)",
          frames: {
            editorTabBarBackground: "var(--night-surface)",
            terminalTitlebarBackground: "var(--night-surface)",
            frameBoxShadowCssValue: "none",
          },
        },
      },
      plugins: [
        starlightTypeDoc({
          entryPoints: [`${PKG}/index.ts`, `${PKG}/ladder.ts`, `${PKG}/experimental.ts`],
          tsconfig: "./typedoc.tsconfig.json",
          // The JavaScript reference; the Python one is python/api.md, the Rust one on docs.rs.
          output: "api/js",
          sidebar: { label: "API reference", collapsed: true },
          typeDoc: {
            entryFileName: "index",
            plugin: ["./typedoc-core-module.mjs", "./typedoc-union-cells.mjs"],
            excludeInternal: true,
            excludePrivate: true,
            excludeProtected: true,
            sort: ["source-order"],
            disableSources: true,
            useCodeBlocks: true,
            parametersFormat: "table",
            interfacePropertiesFormat: "table",
            typeDeclarationFormat: "table",
            sanitizeComments: true,
          },
        }),
        starlightLinksValidator({ errorOnLocalLinks: false, errorOnRelativeLinks: false }),
      ],
      sidebar: nav.map(toSidebar),
    }),
    react(),
  ],
  vite: {
    plugins: [tailwindcss(), liveExamples(path.resolve("."))],
    resolve: { alias: { "@tda-docs/examples": path.resolve("src/tda-docs/examples") } },
    optimizeDeps: { exclude: ["@topolab/tda"] },
  },
});
