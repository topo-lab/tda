#!/usr/bin/env node
/**
 * Writes the hash of every inline script of the built site (dist/, `npm run build` first) into the
 * `script-src` of each Content-Security-Policy of vercel.json, in the order the pages first use them.
 * test/integration/csp.test.ts fails when the two differ.
 *
 *   node scripts/csp-hashes.mjs
 */
import fs from "node:fs";
import path from "node:path";
import crypto from "node:crypto";
import { fileURLToPath } from "node:url";

const SITE = fileURLToPath(new URL("..", import.meta.url));

export function inlineScriptHashes(dist) {
  const pages = (dir) =>
    fs.readdirSync(dir, { withFileTypes: true }).flatMap((e) => {
      const p = path.join(dir, e.name);
      return e.isDirectory() ? pages(p) : e.name.endsWith(".html") ? [p] : [];
    });
  const hashes = new Map();
  for (const file of pages(dist).sort()) {
    const html = fs.readFileSync(file, "utf8");
    for (const m of html.matchAll(/<script(?![^>]*\bsrc=)([^>]*)>([\s\S]*?)<\/script>/g)) {
      if (/type="application\/(?:ld\+)?json"/.test(m[1])) continue;
      const hash = `sha256-${crypto.createHash("sha256").update(m[2]).digest("base64")}`;
      if (!hashes.has(hash)) hashes.set(hash, `${path.relative(dist, file)}: ${m[2].trim().slice(0, 60)}`);
    }
  }
  return hashes;
}

if (process.argv[1] && fileURLToPath(import.meta.url) === path.resolve(process.argv[1])) {
  const hashes = [...inlineScriptHashes(path.join(SITE, "dist")).keys()];
  const file = path.join(SITE, "vercel.json");
  const vercel = JSON.parse(fs.readFileSync(file, "utf8"));
  for (const rule of vercel.headers) {
    const csp = rule.headers.find((h) => h.key === "Content-Security-Policy");
    if (!csp) continue;
    csp.value = csp.value.replace(
      /script-src ([^;]*)/,
      (_, list) =>
        `script-src ${[...list.split(/\s+/).filter((t) => t && !t.startsWith("'sha256-")), ...hashes.map((h) => `'${h}'`)].join(" ")}`,
    );
  }
  fs.writeFileSync(file, JSON.stringify(vercel, null, 2) + "\n");
  console.log(`vercel.json: ${hashes.length} inline script hashes`);
}
