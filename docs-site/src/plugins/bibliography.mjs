/**
 * The References page read as data, with no dependency beyond Node, so the repository's tests can read it
 * without the docs site's packages. remark-citations.mjs renders with it.
 */
import fs from "node:fs";

/**
 * A heading's anchor, as GitHub (github-slugger, which Starlight uses) makes it: lower case, every
 * character but letters, digits, spaces, hyphens and underscores removed, spaces to hyphens, and a
 * repeated anchor suffixed -1, -2, … remark-citations checks it against github-slugger at build time.
 */
export function slugger() {
  const seen = new Map();
  return (text) => {
    const base = text
      .toLowerCase()
      .replace(/[^\p{L}\p{M}\p{N}\p{Pc} -]/gu, "")
      .replace(/ /g, "-");
    let slug = base;
    const n = seen.get(base) ?? 0;
    if (n > 0) slug = `${base}-${n}`;
    seen.set(base, n + 1);
    return slug;
  };
}

/** Markdown inline syntax to plain text, for a link's title. */
export const plain = (s) =>
  s
    .replace(/\[([^\]]*)\]\([^)]*\)/g, "$1")
    .replace(/[*_`]/g, "")
    .trim();

/** The entries of the References page: slug → { heading, line (Markdown), text (plain) }. */
export function loadBibliography(file) {
  const lines = fs.readFileSync(file, "utf8").split("\n");
  const slug = slugger();
  const entries = new Map();
  let inFrontmatter = lines[0] === "---";
  for (let i = inFrontmatter ? 1 : 0; i < lines.length; i++) {
    if (inFrontmatter) {
      if (lines[i] === "---") inFrontmatter = false;
      continue;
    }
    const h = /^(#{2,6}) (.*)$/.exec(lines[i]);
    if (!h) continue;
    const s = slug(h[2]);
    if (h[1] !== "###") continue;
    let j = i + 1;
    while (j < lines.length && lines[j].trim() === "") j++;
    const line = j < lines.length && !lines[j].startsWith("#") ? lines[j] : h[2];
    entries.set(s, { heading: h[2], line, text: plain(line) });
  }
  return entries;
}

/** A citation in a page's source: [@slug], [@slug, locator] or [@a; @b]. */
export const CITE = /\[@([\wÀ-ɏ-]+(?:\s*;\s*@[\wÀ-ɏ-]+)*)(?:,\s*([^\]]+))?\]/g;

/** Every page that cites each entry: slug → [{ title, url }], from the Markdown files under `dir`. */
export function citingPages(dir) {
  const by = new Map();
  const walk = (d) =>
    fs.readdirSync(d, { withFileTypes: true }).flatMap((e) => {
      const p = `${d}/${e.name}`;
      if (e.isDirectory()) return walk(p);
      return /\.mdx?$/.test(e.name) ? [p] : [];
    });
  for (const file of walk(dir)) {
    const text = fs.readFileSync(file, "utf8");
    const title = /^title: (.*)$/m.exec(text)?.[1]?.replace(/^["']|["']$/g, "") ?? file;
    const rel = file
      .slice(dir.length + 1)
      .replace(/\.mdx?$/, "")
      .replace(/(^|\/)index$/, "");
    const url = rel ? `/${rel}/` : "/";
    for (const m of text.matchAll(CITE)) {
      for (const s of m[1].split(";").map((x) => x.trim().replace(/^@/, ""))) {
        const list = by.get(s) ?? [];
        if (!list.some((x) => x.url === url)) list.push({ title, url });
        by.set(s, list);
      }
    }
  }
  return by;
}
