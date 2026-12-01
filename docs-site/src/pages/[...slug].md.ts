/**
 * Every docs page as Markdown, at its own path with .md in place of the trailing slash
 * (/guides/vineyards/ → /guides/vineyards.md): the title, the lede, then the page's source without
 * MDX imports and components (a tab's code blocks stay, one after the other). The "Copy page" button (PageTitle.astro) fetches it; machines can read it.
 * The language markup becomes plain Markdown: the API reference (scripts/gen-reference.mjs) gives each block of
 * one language under the language's name in bold ("**Python**"), so an entry is given in each language in turn,
 * each under its own heading; a name in two languages in a guide as "`maxDim` (Python: `max_dim`)".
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

const LABEL: Record<string, string> = { typescript: "TypeScript", python: "Python", rust: "Rust" };

/** `<div class="lang-text" data-lang="typescript python">` as "**TypeScript and Python**". */
function languageLabel(line: string): string {
  const langs = /^<div class="lang-text" data-lang="([a-z ]+)">\s*$/.exec(line)?.[1];
  if (!langs) return line;
  const names = langs.split(" ").map((l) => LABEL[l] ?? l);
  return `**${names.length > 1 ? `${names.slice(0, -1).join(", ")} and ${names.at(-1)}` : names[0]}**`;
}

export function markdownOf(entry: CollectionEntry<"docs">): string {
  const { title, lede } = entry.data as { title: string; lede?: string };
  let fence: string | null = null;
  const body = (entry.body ?? "")
    .split("\n")
    .map(languageLabel)
    // A code block's lines are kept as they are: its own `import` lines are code, not MDX.
    .filter((line) => {
      const open = /^\s*(`{3,}|~{3,})/.exec(line)?.[1];
      if (fence) {
        if (open && open[0] === fence[0] && open.length >= fence.length) fence = null;
        return true;
      }
      if (open) {
        fence = open;
        return true;
      }
      return (
        !/^import .* from '[^']+';?\s*$/.test(line) &&
        !/^<\/?[A-Z][\w.]*[^>]*>\s*$/.test(line) &&
        !/^<\/?div[^>]*>\s*$/.test(line) &&
        !/^<!--.*-->$/.test(line)
      );
    })
    .map((line) =>
      line.replace(
        /<span class="lang-ts">(.*?)<\/span><span class="lang-py">(.*?)<\/span>/g,
        "$1 (Python: $2)",
      ),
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
