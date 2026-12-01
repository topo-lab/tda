/**
 * Every docs page as Markdown, at its own path with .md in place of the trailing slash
 * (/guides/vineyards/ → /guides/vineyards.md): the title, the lede, then the page's source without
 * MDX imports and components (a tab's code blocks stay, one after the other). The "Copy page" button (PageTitle.astro) fetches it; machines can read it.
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
    .join("\n")
    .replace(/\n{3,}/g, "\n\n")
    .trim();
  return `# ${title}\n\n${lede ? `${lede}\n\n` : ""}${body}\n`;
}

export const GET: APIRoute = ({ props }) =>
  new Response(markdownOf((props as { entry: CollectionEntry<"docs"> }).entry), {
    headers: { "Content-Type": "text/markdown; charset=utf-8" },
  });
