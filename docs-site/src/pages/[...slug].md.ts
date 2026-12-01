/**
 * Every docs page as Markdown, at its own path with .md in place of the trailing slash
 * (/guides/vineyards/ → /guides/vineyards.md): the title, the lede, then the page's source without
 * MDX imports and components (a tab's code blocks stay, one after the other). The "Copy page" button (PageTitle.astro) fetches it; machines can read it.
 * The API reference's language markup (scripts/gen-reference.mjs) becomes plain Markdown: each panel under its
 * language in bold, a name in both languages as "`maxDim` (Python: `max_dim`)".
 */
import type { APIRoute, GetStaticPaths } from "astro";
import { getCollection, type CollectionEntry } from "astro:content";

export const getStaticPaths: GetStaticPaths = async () => {
  const docs = await getCollection("docs");
  return docs.map((entry) => ({
    params: { slug: entry.id === "index" ? "index" : entry.id },
    props: { entry },
  }));
};

export function markdownOf(entry: CollectionEntry<"docs">): string {
  const { title, lede } = entry.data as { title: string; lede?: string };
  const body = (entry.body ?? "")
    .split("\n")
    .filter((line) => !/^import .* from '[^']+';?\s*$/.test(line) && !/^<\/?[A-Z][\w.]*[^>]*>\s*$/.test(line))
    .filter((line) => !/^<\/?div[^>]*>\s*$/.test(line) && !/^<!--.*-->$/.test(line))
    .map((line) =>
      line
        .replace(/^<p class="lang-label">(\w+)<\/p>$/, "**$1**")
        .replace(/^<p class="ref-packages">(.*)<\/p>$/, "$1")
        .replace(/<span class="lang-js">(.*?)<\/span><span class="lang-py">(.*?)<\/span>/g, "$1 (Python: $2)")
        .replace(/<span class="lang-rust-only">(.*?)<\/span>/g, "$1"),
    )
    .join("\n")
    .replace(/\n{3,}/g, "\n\n")
    .trim();
  return `# ${title}\n\n${lede ? `${lede}\n\n` : ""}${body}\n`;
}

export const GET: APIRoute = ({ props }) =>
  new Response(markdownOf((props as { entry: CollectionEntry<"docs"> }).entry), {
    headers: { "Content-Type": "text/markdown; charset=utf-8" },
  });
