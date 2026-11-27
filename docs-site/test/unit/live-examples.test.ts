/**
 * Unit tests of the pure helpers of src/integrations/live-examples.mjs (blockId, runnableBlocks, moduleOf).
 * Run by `npm run test:unit` (Node's test runner; Node strips the TypeScript types).
 */
import fs from "node:fs";
import path from "node:path";
import { describe, test } from "node:test";
import assert from "node:assert/strict";
import { fileURLToPath } from "node:url";
import { blockId, moduleOf, runnableBlocks } from "../../src/integrations/live-examples.mjs";

const DOCS_ROOT = fileURLToPath(new URL("../../src/content/docs/", import.meta.url));

describe("blockId", () => {
  test("matches standard 32-bit FNV-1a vectors as eight lowercase hex digits", () => {
    assert.equal(blockId(""), "811c9dc5");
    assert.equal(blockId("a"), "e40c292c");
    assert.equal(blockId("foobar"), "bf9cf968");
  });

  test("left-pads hashes below 0x10000000 to eight hex digits", () => {
    // Verified on a real docs block whose FNV-1a hash has two leading zeros.
    const vineyards = fs.readFileSync(path.join(DOCS_ROOT, "guides/vineyards.mdx"), "utf8");
    const blocks = runnableBlocks(vineyards);
    const ids = blocks.map((b) => blockId(b.code));
    assert.ok(ids.includes("005f97d6"), `expected leading-zero id 005f97d6 in ${JSON.stringify(ids)}`);
    for (const id of ids) assert.match(id, /^[0-9a-f]{8}$/);
  });

  test("matches known ids of real docs pages and changes when code changes", () => {
    const vineyards = fs.readFileSync(path.join(DOCS_ROOT, "guides/vineyards.mdx"), "utf8");
    const blocks = runnableBlocks(vineyards);
    assert.deepEqual(
      blocks.map((b) => blockId(b.code)),
      ["abbf24ce", "d0393679", "005f97d6", "2c981e0e"],
    );
    assert.notEqual(blockId(blocks[0]!.code), blockId(`${blocks[0]!.code}\n`));
    assert.notEqual(blockId(blocks[0]!.code), blockId(blocks[0]!.code.replace("load()", "load ()")));
  });
});

describe("runnableBlocks", () => {
  test("extracts js and javascript blocks importing @topolab/tda, /ladder, or /experimental that log", () => {
    const md = [
      "# Title",
      "",
      "```js",
      "import { load, version } from '@topolab/tda';",
      "await load();",
      "console.log(version());",
      "```",
      "",
      "Some prose.",
      "",
      "```javascript",
      "import { load, cl4Catalogue } from '@topolab/tda/ladder';",
      "await load();",
      "console.log(cl4Catalogue().length);",
      "```",
      "",
      "```js",
      "import { load } from '@topolab/tda';",
      "import { prepareComplex } from '@topolab/tda/experimental';",
      "await load();",
      "console.log(typeof prepareComplex);",
      "```",
    ].join("\n");

    const blocks = runnableBlocks(md);
    assert.equal(blocks.length, 3);
    assert.equal(blocks[0]!.line, 4);
    assert.equal(
      blocks[0]!.code,
      ["import { load, version } from '@topolab/tda';", "await load();", "console.log(version());"].join(
        "\n",
      ),
    );
    assert.equal(blocks[1]!.line, 12);
    assert.equal(blocks[2]!.line, 18);
  });

  test("ignores non-runnable blocks (no package import, unknown subpath, no console.log, non-js fence)", () => {
    const md = [
      // No package import
      "```js",
      "import { readFile } from 'node:fs';",
      "console.log(typeof readFile);",
      "```",
      // Unknown subpath of @topolab/tda
      "```js",
      "import { foo } from '@topolab/tda/other';",
      "console.log(foo);",
      "```",
      // Package import but no console.log( (e.g. a Web Worker script)
      "```js",
      "import { load, ripsPersistence } from '@topolab/tda';",
      "await load();",
      "self.postMessage(ripsPersistence);",
      "```",
      // Mentions console.log without calling it
      "```js",
      "import { load } from '@topolab/tda';",
      "const log = console.log;",
      "```",
      // Non-js language fences
      "```ts",
      "import { load, version } from '@topolab/tda';",
      "console.log(version());",
      "```",
      "```bash",
      "import { load } from '@topolab/tda'; console.log(1);",
      "```",
      "```",
      "import { load } from '@topolab/tda';",
      "console.log(1);",
      "```",
    ].join("\n");

    assert.deepEqual(runnableBlocks(md), []);
  });

  test("returns empty array for empty or fence-free markdown", () => {
    assert.deepEqual(runnableBlocks(""), []);
    assert.deepEqual(runnableBlocks("# Just prose\n\nNo code blocks here.\n"), []);
  });
});

describe("moduleOf", () => {
  test("hoists single and multiple import lines and wraps a multi-line body in an async default export", () => {
    const code = [
      "import { load, pointCloud } from '@topolab/tda';",
      "import { prepareComplex } from '@topolab/tda/experimental'  ",
      "",
      "await load();",
      "const pts = pointCloud([",
      "  [0, 0],",
      "  [1, 0],",
      "]);",
      "console.log(pts.d);",
      "console.log(pts.coords.length);",
    ].join("\n");

    assert.equal(
      moduleOf(code),
      [
        "import { load, pointCloud } from '@topolab/tda';",
        "import { prepareComplex } from '@topolab/tda/experimental'  ",
        "export default async function (console) {",
        "",
        "await load();",
        "const pts = pointCloud([",
        "  [0, 0],",
        "  [1, 0],",
        "]);",
        "console.log(pts.d);",
        "console.log(pts.coords.length);",
        "}",
        "",
      ].join("\n"),
    );
  });

  test("hoists imports placed after comments or code, without hoisting non-import lines", () => {
    const code = [
      "// setup",
      "import { load } from '@topolab/tda';",
      "const note = \"import x from 'y'\";",
      "// import { ignored } from '@topolab/tda';",
      "import { intervalName } from '@topolab/tda/ladder'",
      "console.log(note, intervalName);",
    ].join("\n");

    const mod = moduleOf(code);
    const lines = mod.split("\n");
    assert.equal(lines[0], "import { load } from '@topolab/tda';");
    assert.equal(lines[1], "import { intervalName } from '@topolab/tda/ladder'");
    assert.equal(lines[2], "export default async function (console) {");
    assert.ok(lines.includes("// setup"));
    assert.ok(lines.includes("const note = \"import x from 'y'\";"));
    assert.ok(lines.includes("// import { ignored } from '@topolab/tda';"));
    assert.ok(lines.includes("console.log(note, intervalName);"));
  });

  test("produces an executable async module that forwards printed values to the given console", async () => {
    const code = [
      "const values = [1, 2, 3];",
      "const sum = await Promise.resolve(values.reduce((a, b) => a + b, 0));",
      "console.log('sum', sum);",
      "console.log(values);",
    ].join("\n");

    const source = moduleOf(code);
    const mod = (await import(`data:text/javascript;base64,${Buffer.from(source).toString("base64")}`)) as {
      default: (c: Pick<Console, "log">) => Promise<void>;
    };
    const printed: unknown[][] = [];
    await mod.default({ log: (...args: unknown[]) => printed.push(args) });
    assert.deepEqual(printed, [["sum", 6], [[1, 2, 3]]]);
  });
});
