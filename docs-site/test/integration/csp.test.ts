/**
 * The built site's inline scripts against the page policy of vercel.json: every inline script of every page
 * (the language script of the head, the picker's, the table of contents', Starlight's own) has its hash in
 * `script-src`, and the policy lists no hash that no page uses. Run by `npm run test:integration`, after the
 * build. `node scripts/csp-hashes.mjs` writes the hashes.
 */
import fs from "node:fs";
import path from "node:path";
import { test } from "node:test";
import assert from "node:assert/strict";
import { fileURLToPath } from "node:url";
import { inlineScriptHashes } from "../../scripts/csp-hashes.mjs";

const SITE = fileURLToPath(new URL("../../", import.meta.url));
const DIST = path.join(SITE, "dist");

test("every inline script of the built pages is allowed by its hash, and every hash is used", () => {
  assert.ok(fs.existsSync(DIST), "run npm run build first");
  const used: Map<string, string> = inlineScriptHashes(DIST);
  const vercel = JSON.parse(fs.readFileSync(path.join(SITE, "vercel.json"), "utf8"));
  for (const rule of vercel.headers) {
    const csp = rule.headers.find((h: { key: string }) => h.key === "Content-Security-Policy");
    if (!csp) continue;
    const listed = new Set<string>(csp.value.match(/sha256-[A-Za-z0-9+/=]+/g) ?? []);
    for (const [hash, where] of used)
      assert.ok(
        listed.has(hash),
        `${rule.source}: ${hash} is not listed (${where}): run node scripts/csp-hashes.mjs`,
      );
    for (const hash of listed)
      assert.ok(used.has(hash), `${rule.source}: ${hash} is listed but no page uses it`);
  }
});
