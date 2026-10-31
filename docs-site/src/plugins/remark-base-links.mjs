/**
 * The shared content links between pages root-absolute without the base (`/guides/rips-complex/`); this
 * prefixes the site base, so the same Markdown works at / and at /tda/.
 */
import { visit } from "unist-util-visit";

export function remarkBaseLinks({ base }) {
  const prefix = base.replace(/\/$/, "");
  return () => (tree) => {
    if (!prefix) return;
    visit(tree, "link", (node) => {
      if (node.url.startsWith("/") && !node.url.startsWith("//") && !node.url.startsWith(`${prefix}/`)) {
        node.url = `${prefix}${node.url}`;
      }
    });
  };
}
