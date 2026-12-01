/**
 * A heading may end with `{#id}`: the id of its anchor, in place of the one github-slugger makes from its
 * text. The API reference (scripts/gen-reference.mjs) names each entry's anchor after the entry, whatever
 * language its heading shows.
 */
import { visit } from "unist-util-visit";

const ID = /\s*\{#([\w.-]+)\}\s*$/;

export function remarkHeadingIds() {
  return (tree) => {
    visit(tree, "heading", (node) => {
      const last = node.children.at(-1);
      if (last?.type !== "text") return;
      const m = ID.exec(last.value);
      if (!m) return;
      last.value = last.value.slice(0, m.index);
      if (!last.value) node.children.pop();
      node.data = { ...node.data, hProperties: { ...node.data?.hProperties, id: m[1] } };
    });
  };
}
