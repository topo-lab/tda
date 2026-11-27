import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { defineConfig } from "cypress";
import { allBlocks, blockId, runnableBlocks } from "./src/integrations/live-examples.mjs";

const DOCS_SITE_ROOT = fileURLToPath(new URL(".", import.meta.url));
const DOCS_DIR = path.join(DOCS_SITE_ROOT, "src/content/docs");

function docsFiles(dir: string): string[] {
  return fs.readdirSync(dir, { withFileTypes: true }).flatMap((e) => {
    const p = path.join(dir, e.name);
    if (e.isDirectory()) return docsFiles(p);
    return /\.mdx?$/.test(e.name) ? [p] : [];
  });
}

/** Matches show() in src/scripts/live-examples.ts: typed arrays as arrays, -0, objects, Infinity. */
function show(v: unknown): string {
  if (ArrayBuffer.isView(v) && !(v instanceof DataView))
    return show(Array.from(v as unknown as ArrayLike<number>));
  if (Array.isArray(v)) return `[${v.map(show).join(", ")}]`;
  if (typeof v === "string") return v;
  if (typeof v === "number") return Object.is(v, -0) ? "-0" : String(v);
  if (v && typeof v === "object") {
    return `{ ${Object.entries(v)
      .map(([k, x]) => `${k}: ${typeof x === "string" ? `'${x}'` : show(x)}`)
      .join(", ")} }`;
  }
  return String(v);
}

function parseCommentValue(expr: string): string | null {
  try {
    const args = new Function(`return [${expr}];`)() as unknown[];
    return args.map(show).join(" ");
  } catch {
    return null;
  }
}

/** Expected printed line for each console.log(...) in a block, or null if it has no parseable value comment. */
function expectedLines(code: string): (string | null)[] {
  const lines = code.split("\n");
  const out: (string | null)[] = [];
  for (let i = 0; i < lines.length; i++) {
    const line = lines[i]!;
    const logIdx = line.indexOf("console.log(");
    if (logIdx === -1) continue;
    const sep = line.indexOf(" // ", logIdx);
    if (sep !== -1) {
      out.push(parseCommentValue(line.slice(sep + 4)));
      continue;
    }
    const next = lines[i + 1]?.trim();
    if (next && next.startsWith("// ")) {
      out.push(parseCommentValue(next.slice(3)));
      continue;
    }
    out.push(null);
  }
  return out;
}

function pagePathOf(file: string): string {
  const rel = path
    .relative(DOCS_DIR, file)
    .replace(/\\/g, "/")
    .replace(/\.mdx?$/, "");
  return rel === "index" ? "/" : `/${rel}/`;
}

// Against `npm run preview` (the built site, port 58912). CYPRESS_BASE_URL overrides it.
export default defineConfig({
  allowCypressEnv: false,
  e2e: {
    baseUrl: process.env.CYPRESS_BASE_URL ?? "http://localhost:58912",
    specPattern: "cypress/e2e/**/*.cy.ts",
    supportFile: "cypress/support/e2e.ts",
    video: false,
    screenshotOnRunFailure: true,
    viewportWidth: 1440,
    viewportHeight: 900,
    defaultCommandTimeout: 15000,
    setupNodeEvents(on) {
      on("task", {
        liveExamplePages() {
          const built = allBlocks(DOCS_SITE_ROOT);
          const pages = [];
          for (const file of docsFiles(DOCS_DIR).sort()) {
            const blocks = runnableBlocks(fs.readFileSync(file, "utf8"));
            if (blocks.length === 0) continue;
            pages.push({
              path: pagePathOf(file),
              file: path.relative(DOCS_SITE_ROOT, file),
              blocks: blocks.map((b) => {
                const id = blockId(b.code);
                if (!built.has(id)) {
                  throw new Error(`runnable block ${id} (${file}:${b.line}) missing from allBlocks()`);
                }
                return {
                  id,
                  line: b.line,
                  expectedLines: expectedLines(b.code),
                };
              }),
            });
          }
          return {
            uniqueModuleIds: [...built.keys()].sort(),
            pages,
          };
        },
      });
    },
  },
});
