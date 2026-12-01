/**
 * A heading may end with `{#id}`: the id of its anchor, in place of the one github-slugger makes from its
 * text. The API reference (scripts/gen-reference.mjs) names each entry's anchor after the entry, whatever
 * language its heading shows. Such a heading weighs in search as body text does (Pagefind weighs an h3 5): the
 * name of an API entry in snake_case is words ("alpha_complex" is alpha + complex), and an API page should not
 * outrank the guide of the same name for a concept query.
 */
import { visit } from "unist-util-visit";

const ID = /\s*\{#([\w.:-]+)\}\s*$/;

export function remarkHeadingIds() {
  return (tree) => {
    visit(tree, "heading", (node) => {
      const last = node.children.at(-1);
      if (last?.type !== "text") return;
      const m = ID.exec(last.value);
      if (!m) return;
      last.value = last.value.slice(0, m.index);
      if (!last.value) node.children.pop();
      node.data = {
        ...node.data,
        hProperties: { ...node.data?.hProperties, id: m[1], "data-pagefind-weight": "1" },
      };
    });
  };
}
