/**
 * Runnable code blocks. Every ```js block of the docs pages that imports the package ('@topolab/tda',
 * '/ladder' or '/experimental') and prints with console.log becomes a module at build time, so the page can run it without eval (the
 * page policy has no 'unsafe-eval'): its import lines stay at the top, the rest becomes the body of
 * `export default async function (console) { … }`, and the caller passes a console that records what the
 * block prints. `virtual:live-examples` maps each block's id (FNV-1a of its code, as Expressive Code's
 * copy button carries it) to a dynamic import of its module; src/scripts/live-examples.ts finds the block
 * on the page by the same id. test/docs_examples.test.mjs runs the same blocks in Node.
 */
import fs from "node:fs";
import path from "node:path";

const PACKAGE = /from '@topolab\/tda(?:\/(?:ladder|experimental))?'/;

/** FNV-1a, 32 bits, as eight hex digits: the id of a block's code. Same in live-examples.ts. */
export function blockId(code) {
  let h = 0x811c9dc5;
  for (let i = 0; i < code.length; i++) {
    h ^= code.charCodeAt(i);
    h = Math.imul(h, 0x01000193) >>> 0;
  }
  return h.toString(16).padStart(8, "0");
}

/** The ```js blocks of a Markdown text that import the package, with their first line number. */
export function runnableBlocks(text) {
  const lines = text.split("\n");
  const out = [];
  for (let i = 0; i < lines.length; i++) {
    const fence = /^```(\S*)/.exec(lines[i]);
    if (!fence) continue;
    let j = i + 1;
    while (j < lines.length && lines[j] !== "```") j++;
    const code = lines.slice(i + 1, j).join("\n");
    // Runnable: imports the package and prints. (A worker's file, which only posts messages, is not.)
    if (
      (fence[1] === "js" || fence[1] === "javascript") &&
      PACKAGE.test(code) &&
      code.includes("console.log(")
    ) {
      out.push({ line: i + 2, code });
    }
    i = j;
  }
  return out;
}

/** A block as a module whose default export runs it with the console it is given. */
export function moduleOf(code) {
  const lines = code.split("\n");
  const imports = lines.filter((l) => /^import .* from '[^']+';?\s*$/.test(l));
  const body = lines.filter((l) => !imports.includes(l));
  return `${imports.join("\n")}\nexport default async function (console) {\n${body.join("\n")}\n}\n`;
}

function docsFiles(dir) {
  return fs.readdirSync(dir, { withFileTypes: true }).flatMap((e) => {
    const p = path.join(dir, e.name);
    if (e.isDirectory()) return docsFiles(p);
    return /\.mdx?$/.test(e.name) ? [p] : [];
  });
}

/** Every runnable block of the docs, by id. */
export function allBlocks(root) {
  const byId = new Map();
  for (const file of docsFiles(path.join(root, "src/content/docs"))) {
    for (const b of runnableBlocks(fs.readFileSync(file, "utf8"))) {
      byId.set(blockId(b.code), { ...b, file: path.relative(root, file) });
    }
  }
  return byId;
}

const REGISTRY = "virtual:live-examples";
const PREFIX = "virtual:live-example/";

/** The Vite plugin: the registry and one module per block. */
export function liveExamples(root) {
  return {
    name: "topolab-live-examples",
    resolveId(id) {
      if (id === REGISTRY || id.startsWith(PREFIX)) return `\0${id}`;
      return null;
    },
    load(id) {
      if (id === `\0${REGISTRY}`) {
        const entries = [...allBlocks(root).keys()].map((k) => `  "${k}": () => import("${PREFIX}${k}.js"),`);
        return `export default {\n${entries.join("\n")}\n};\n`;
      }
      if (id.startsWith(`\0${PREFIX}`)) {
        const key = id.slice(PREFIX.length + 1).replace(/\.js$/, "");
        const block = allBlocks(root).get(key);
        if (!block) throw new Error(`no runnable block ${key}`);
        return moduleOf(block.code);
      }
      return null;
    },
  };
}
