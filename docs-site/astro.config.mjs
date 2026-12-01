// @ts-check
import fs from "node:fs";
import path from "node:path";
import { defineConfig } from "astro/config";
import starlight from "@astrojs/starlight";
import react from "@astrojs/react";
import tailwindcss from "@tailwindcss/vite";
import starlightLinksValidator from "starlight-links-validator";
import { remarkBaseLinks } from "./src/plugins/remark-base-links.mjs";
import { remarkCitations } from "./src/plugins/remark-citations.mjs";
import { remarkHeadingIds } from "./src/plugins/remark-heading-ids.mjs";
import { remarkLanguageBlocks } from "./src/plugins/remark-language-blocks.mjs";
import { mainSkipTarget } from "./src/integrations/main-skip-target.mjs";
import { liveExamples } from "./src/integrations/live-examples.mjs";
import { changelog } from "./src/integrations/changelog.mjs";

/**
 * The site base: SITE_BASE if set; otherwise /tda/docs/ for a Vercel production build
 * (https://topolab.ai/tda/docs/, docs/URL_HIERARCHY.md in topolab-site) and / everywhere else (dev, local
 * preview, Vercel previews).
 */
const BASE = process.env.SITE_BASE ?? (process.env.VERCEL_ENV === "production" ? "/tda/docs/" : "/");

/** The sidebar: nav.json; an entry with a `link` (the Rust crate on docs.rs) is an external link. */
const nav = JSON.parse(fs.readFileSync(path.resolve("src/tda-docs/nav.json"), "utf8"));
/** @param {any} entry @returns {any} */
const toSidebar = (entry) =>
  entry.items
    ? { label: entry.label, items: entry.items.map(toSidebar) }
    : entry.link
      ? { label: entry.label, link: entry.link }
      : { label: entry.label, slug: entry.slug };

/**
 * The earlier URLs of the reference and of the per-language Getting started pages, and where each now is
 * (scripts/gen-reference.mjs writes the list): a static page that redirects.
 */
const redirects = Object.fromEntries(
  Object.entries(
    JSON.parse(fs.readFileSync(path.resolve("src/tda-docs/reference/redirects.json"), "utf8")),
  ).map(
    // Astro serves the old path under the base but writes the destination as given.
    ([from, to]) => [from, `${BASE.replace(/\/$/, "")}${to}`],
  ),
);

export default defineConfig({
  site: "https://topolab.ai",
  base: BASE,
  trailingSlash: "always",
  server: { port: 58911 },
  redirects,
  markdown: {
    remarkPlugins: [
      remarkHeadingIds,
      remarkLanguageBlocks({ entries: path.resolve("src/tda-docs/reference/entries.json") }),
      remarkCitations({ bibliography: path.resolve("src/content/docs/references.md") }),
      remarkBaseLinks({ base: BASE }),
    ],
  },
  integrations: [
    changelog(path.resolve(".")),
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
       * symbol queries the API page; the other weights stay at Starlight's defaults. An API reference page
       * holds many symbols, each a prefix match for a concept query's words ("rips" in ripsPersistence and
       * ripsVineyard), so the concept field weighs eight times the symbol field (measured 2026-12-01 on
       * rips complex, zigzag persistence, two-parameter persistence, cubical complex, alpha complex,
       * alphaPersistence, ripsPersistence).
       */
      lastUpdated: true,
      pagefind: { ranking: { metaWeights: { title: 0, concept: 80, symbol: 10 } } },
      customCss: ["./src/styles/global.css"],
      components: {
        Head: "./src/components/Head.astro",
        SkipLink: "./src/components/SkipLink.astro",
        Sidebar: "./src/components/Sidebar.astro",
        SiteTitle: "./src/components/SiteTitle.astro",
        ThemeProvider: "./src/components/ThemeProvider.astro",
        // The header's right side: the language and theme switches (in the mobile menu on a phone).
        ThemeSelect: "./src/components/HeaderControls.astro",
        MobileMenuFooter: "./src/components/MobileMenuFooter.astro",
        Footer: "./src/components/Footer.astro",
        TwoColumnContent: "./src/components/TwoColumnContent.astro",
        PageTitle: "./src/components/PageTitle.astro",
        MarkdownContent: "./src/components/MarkdownContent.astro",
      },
      expressiveCode: {
        // Light code on the light theme, night code on the dark one: Starlight shows the theme of its data-theme.
        themes: ["github-dark-default", "github-light-default"],
        // The same code surface as the OT docs (ot-wasm/docs-site/astro.config.mjs).
        styleOverrides: {
          borderRadius: "0",
          borderColor: "var(--code-line)",
          borderWidth: "0.5px",
          codeBackground: "var(--code-bg)",
          codeFontFamily: "var(--font-mono)",
          codeFontSize: "var(--text-label)",
          codeLineHeight: "1.9",
          uiFontFamily: "var(--font-mono)",
          frames: {
            editorBackground: "var(--code-bg)",
            terminalBackground: "var(--code-bg)",
            editorTabBarBackground: "var(--code-surface)",
            terminalTitlebarBackground: "var(--code-surface)",
            frameBoxShadowCssValue: "none",
          },
        },
      },
      plugins: [starlightLinksValidator({ errorOnLocalLinks: false, errorOnRelativeLinks: false })],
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
