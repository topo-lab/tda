/**
 * The language tabs of the MDX pages (`<Tabs syncKey="language">` with a `<TabItem>` per language) as blocks
 * the reader's language shows (src/styles/language.css):
 *
 * - each panel starts with its language's label (hidden), which src/styles/language.css selects the panel by;
 * - the tabs are wrapped in `<div class="lang-block" data-langs="typescript python">`, the languages they
 *   have;
 * - for Python or Rust when the block has no panel for it, a note after the tabs (shown for that language,
 *   with the TypeScript panel) links the reference entries of the functions the TypeScript code imports, in
 *   that language.
 *
 * The entries' URLs in each language come from src/tda-docs/reference/entries.json (scripts/gen-reference.mjs).
 */
import fs from "node:fs";

const LANGS = { TypeScript: "typescript", Python: "python", Rust: "rust" };
const NAMES = { python: "Python", rust: "Rust" };
const NOT_ENTRIES = new Set(["load", "unload", "isLoaded"]);

const attr = (node, name) =>
  node.attributes?.find((a) => a.type === "mdxJsxAttribute" && a.name === name)?.value;
const element = (name, attributes, children) => ({
  type: "mdxJsxFlowElement",
  name,
  attributes: Object.entries(attributes).map(([k, v]) => ({ type: "mdxJsxAttribute", name: k, value: v })),
  children,
});

/** The functions a TypeScript block imports from the package, as `specifier name` keys of entries.json. */
function imported(code) {
  const out = [];
  for (const m of code.matchAll(
    /import\s*\{([^}]*)\}\s*from\s*'(@topolab\/tda(?:\/ladder|\/experimental)?)'/g,
  ))
    for (const name of m[1].split(",").map((s) => s.trim().split(/\s+as\s+/)[0]))
      if (name && !NOT_ENTRIES.has(name)) out.push(`${m[2]} ${name}`);
  return out;
}

export function remarkLanguageBlocks({ entries: file }) {
  const entries = JSON.parse(fs.readFileSync(file, "utf8"));
  return () => (tree) => {
    const visit = (parent) => {
      parent.children?.forEach((node, i) => {
        if (
          node.type === "mdxJsxFlowElement" &&
          node.name === "Tabs" &&
          attr(node, "syncKey") === "language"
        ) {
          parent.children[i] = block(node, entries);
          return;
        }
        visit(node);
      });
    };
    visit(tree);
  };
}

function block(tabs, entries) {
  const items = tabs.children.filter((c) => c.type === "mdxJsxFlowElement" && c.name === "TabItem");
  const langs = [];
  let code = "";
  for (const item of items) {
    const label = attr(item, "label");
    const lang = LANGS[label];
    if (!lang) throw new Error(`a language tab labelled "${label}": use TypeScript, Python or Rust`);
    langs.push(lang);
    item.children.unshift(
      element("p", { class: "lang-label", "data-lang": lang }, [{ type: "text", value: label }]),
    );
    if (lang === "typescript")
      code = item.children
        .filter((c) => c.type === "code")
        .map((c) => c.value)
        .join("\n");
  }
  const notes = [];
  for (const lang of ["python", "rust"]) {
    if (langs.includes(lang) || !langs.includes("typescript")) continue;
    const keys = [...new Set(imported(code))].filter((k) => entries[k]);
    const links = keys.map((k) => ({
      type: "link",
      url: entries[k][lang],
      children: [{ type: "inlineCode", value: k.split(" ")[1] }],
    }));
    const children = [{ type: "text", value: `No ${NAMES[lang]} version of this example; ` }];
    if (links.length) {
      children.push({
        type: "text",
        value: `the API reference gives the ${NAMES[lang]} ${lang === "rust" ? "items" : "functions"} for `,
      });
      links.forEach((link, k) => {
        if (k > 0) children.push({ type: "text", value: k === links.length - 1 ? " and " : ", " });
        children.push(link);
      });
      children.push({ type: "text", value: "." });
    } else {
      children.push({
        type: "link",
        url: `/api/?lang=${lang}`,
        children: [{ type: "text", value: "the API reference" }],
      });
      children.push({ type: "text", value: ` lists every function in ${NAMES[lang]}.` });
    }
    notes.push(element("div", { class: "lang-note", "data-lang": lang }, [{ type: "paragraph", children }]));
  }
  return element("div", { class: "lang-block", "data-langs": langs.join(" ") }, [tabs, ...notes]);
}
