/**
 * Citations, numbered per page. The References page (src/content/docs/references.md) is the one source of
 * every bibliographic entry: a `###` heading (its anchor is the slug) and the paragraph after it.
 *
 * In any other page a citation is written `[@slug]`, `[@slug, Thm. 9]` (a locator) or `[@a; @b]`. The
 * page numbers its sources in the order they are first cited: `[1]`, `[2]`, … Each number links to the
 * entry in a "References" list the plugin adds at the end of the page, with the entry's bibliographic
 * line copied from the References page. An unknown slug fails the build.
 *
 * The References page itself lists every entry, unnumbered, with a "Cited in:" line naming the pages
 * that cite it.
 */
import fs from "node:fs";
import GithubSlugger from "github-slugger";
import { CITE, citingPages, loadBibliography, slugger } from "./bibliography.mjs";
import { unified } from "unified";
import remarkParse from "remark-parse";
import { visit, SKIP } from "unist-util-visit";

/** Links written for readers outside the site (README, doc comments) point here; on the site they are local. */
const SITE = "https://topolab.ai/tda/docs/";

/** A line of Markdown as inline mdast nodes. */
const inline = (md) =>
  unified().use(remarkParse).parse(md).children[0]?.children ?? [{ type: "text", value: md }];

export { loadBibliography } from "./bibliography.mjs";

export function remarkCitations({ bibliography }) {
  const entries = loadBibliography(bibliography);
  // The anchors bibliography.mjs makes must be the ones Starlight (github-slugger) gives the headings.
  const ours = slugger();
  const theirs = new GithubSlugger();
  for (const line of fs.readFileSync(bibliography, "utf8").split("\n")) {
    const h = /^#{2,6} (.*)$/.exec(line);
    if (h && ours(h[1]) !== theirs.slug(h[1]))
      throw new Error(`references.md: the anchor of "${h[1]}" differs from github-slugger's`);
  }
  const citing = citingPages(bibliography.replace(/\/references\.md$/, ""));
  return () => (tree, file) => {
    const path = String(file.path ?? file.history?.[0] ?? "");
    visit(tree, "link", (node) => {
      if (node.url.startsWith(SITE)) node.url = node.url.slice(SITE.length - 1);
    });

    if (path.endsWith("/references.md")) {
      // Each entry keeps its anchor; under it, the pages that cite it.
      const slugger = new GithubSlugger();
      const kids = tree.children;
      const marks = [];
      kids.forEach((node, i) => {
        if (node.type !== "heading") return;
        const slug = slugger.slug(node.children.map((c) => c.value ?? "").join(""));
        if (node.depth !== 3 || !entries.has(slug)) return;
        node.data = { ...node.data, hProperties: { ...node.data?.hProperties, id: slug } };
        marks.push({ i, slug });
      });
      for (const { i, slug } of marks.reverse()) {
        let end = i + 1;
        while (end < kids.length && kids[end].type !== "heading") end++;
        const pages = citing.get(slug) ?? [];
        if (pages.length === 0) continue;
        const children = [{ type: "text", value: "Cited in: " }];
        pages.forEach((pg, k) => {
          if (k > 0) children.push({ type: "text", value: ", " });
          children.push({ type: "link", url: pg.url, children: [{ type: "text", value: pg.title }] });
        });
        children.push({ type: "text", value: "." });
        kids.splice(end, 0, {
          type: "paragraph",
          data: { hProperties: { className: ["cited-in"] } },
          children,
        });
      }
      return;
    }

    const order = new Map();
    visit(tree, "text", (node, index, parent) => {
      if (!parent || index === undefined) return;
      CITE.lastIndex = 0;
      if (!CITE.test(node.value)) return;
      CITE.lastIndex = 0;
      const out = [];
      let last = 0;
      for (const m of node.value.matchAll(CITE)) {
        if (m.index > last) out.push({ type: "text", value: node.value.slice(last, m.index) });
        const slugs = m[1].split(";").map((s) => s.trim().replace(/^@/, ""));
        out.push({ type: "text", value: "[" });
        slugs.forEach((slug, k) => {
          const entry = entries.get(slug);
          if (!entry) throw new Error(`${path}: no reference "${slug}" on the References page`);
          if (!order.has(slug)) order.set(slug, order.size + 1);
          if (k > 0) out.push({ type: "text", value: ", " });
          out.push({
            type: "link",
            url: `#ref-${slug}`,
            title: entry.text,
            data: { hProperties: { className: ["cite"] } },
            children: [{ type: "text", value: String(order.get(slug)) }],
          });
        });
        if (m[2]) out.push({ type: "text", value: `, ${m[2].trim()}` });
        out.push({ type: "text", value: "]" });
        last = m.index + m[0].length;
      }
      if (last < node.value.length) out.push({ type: "text", value: node.value.slice(last) });
      parent.children.splice(index, 1, ...out);
      return [SKIP, index + out.length];
    });
    if (order.size === 0) return;

    // The page's own list: its sources in citation order, each linked from its number.
    tree.children.push({ type: "heading", depth: 2, children: [{ type: "text", value: "References" }] });
    for (const [slug, n] of order) {
      tree.children.push({
        type: "paragraph",
        data: { hProperties: { id: `ref-${slug}`, className: ["ref-entry"] } },
        children: [{ type: "text", value: `[${n}] ` }, ...inline(entries.get(slug).line)],
      });
    }
  };
}
