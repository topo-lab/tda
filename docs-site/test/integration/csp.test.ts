/**
 * The built site's inline scripts against the page policy of vercel.json: every inline script of every page
 * (the language script of the head, the picker's, the table of contents', Starlight's own) has its hash in
 * `script-src`, and the policy lists no hash that no page uses. Run by `npm run test:integration`, after the
 * build.
 */
import fs from "node:fs";
import path from "node:path";
import crypto from "node:crypto";
import { test } from "node:test";
import assert from "node:assert/strict";
import { fileURLToPath } from "node:url";

const SITE = fileURLToPath(new URL("../../", import.meta.url));
const DIST = path.join(SITE, "dist");

const pages = (dir: string): string[] =>
  fs.readdirSync(dir, { withFileTypes: true }).flatMap((e) => {
    const p = path.join(dir, e.name);
    return e.isDirectory() ? pages(p) : e.name.endsWith(".html") ? [p] : [];
  });

test("every inline script of the built pages is allowed by its hash, and every hash is used", () => {
  assert.ok(fs.existsSync(DIST), "run npm run build first");
  const used = new Map<string, string>();
  for (const file of pages(DIST)) {
    const html = fs.readFileSync(file, "utf8");
    // A redirect page (astro.config.mjs) has no script.
    for (const m of html.matchAll(/<script(?![^>]*\bsrc=)([^>]*)>([\s\S]*?)<\/script>/g)) {
      if (/type="application\/(?:ld\+)?json"/.test(m[1]!)) continue;
      const hash = `sha256-${crypto.createHash("sha256").update(m[2]!).digest("base64")}`;
      if (!used.has(hash)) used.set(hash, `${path.relative(DIST, file)}: ${m[2]!.trim().slice(0, 60)}`);
    }
  }
  const vercel = JSON.parse(fs.readFileSync(path.join(SITE, "vercel.json"), "utf8"));
  for (const rule of vercel.headers) {
    const csp = rule.headers.find((h: { key: string }) => h.key === "Content-Security-Policy");
    if (!csp) continue;
    const listed = new Set<string>(csp.value.match(/sha256-[A-Za-z0-9+/=]+/g) ?? []);
    for (const [hash, where] of used) assert.ok(listed.has(hash), `${rule.source}: ${hash} is not listed (${where})`);
    for (const hash of listed) assert.ok(used.has(hash), `${rule.source}: ${hash} is listed but no page uses it`);
  }
});
