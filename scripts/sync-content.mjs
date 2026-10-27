#!/usr/bin/env node
/**
 * Copies the one content source of the documentation (the tda-docs-content folder) into this site.
 *
 *   node scripts/sync-content.mjs           copy (predev, prebuild); without the source folder, keep the
 *                                           committed copy (a deploy that uploads this repo alone)
 *   node scripts/sync-content.mjs --check   fail unless the committed copy equals the source, byte for byte
 *
 * The source is $TDA_DOCS_CONTENT, default ../tda-docs-content. The copy is generated: edit the source.
 * TARGETS maps each source folder or file to its place in this site.
 */
import fs from "node:fs";
import path from "node:path";
import { execFileSync } from "node:child_process";

const ROOT = path.resolve(import.meta.dirname, "..");
const SOURCE = path.resolve(ROOT, process.env.TDA_DOCS_CONTENT ?? "../tda-docs-content");
const TARGETS = {
  pages: "src/content/docs",
  examples: "src/tda-docs/examples",
  "nav.json": "src/tda-docs/nav.json",
};
/** Files under a target that belong to this site, not to the content: the splash page and the generated API. */
const OWN = [/^src\/content\/docs\/index\.mdx$/, /^src\/content\/docs\/api\//];
const STAMP = "src/tda-docs/SOURCE.json";
const check = process.argv.includes("--check");

function files(dir) {
  if (!fs.existsSync(dir)) return [];
  if (fs.statSync(dir).isFile()) return [""];
  return fs
    .readdirSync(dir, { recursive: true, withFileTypes: true })
    .filter((e) => e.isFile() && !e.name.startsWith("."))
    .map((e) => path.relative(dir, path.join(e.parentPath, e.name)))
    .sort();
}

if (!fs.existsSync(path.join(SOURCE, "nav.json"))) {
  if (check) {
    console.error(`content:check: no content source at ${SOURCE} (set TDA_DOCS_CONTENT)`);
    process.exit(1);
  }
  console.log(`content:sync: no content source at ${SOURCE}; using the committed copy`);
  process.exit(0);
}

const problems = [];
for (const [from, to] of Object.entries(TARGETS)) {
  const src = path.join(SOURCE, from);
  const dst = path.join(ROOT, to);
  const want = files(src);
  const have = files(dst).filter(
    (rel) => !OWN.some((re) => re.test(path.relative(ROOT, path.join(dst, rel)).split(path.sep).join("/"))),
  );
  for (const rel of new Set([...want, ...have])) {
    const a = path.join(src, rel);
    const b = path.join(dst, rel);
    const same = fs.existsSync(a) && fs.existsSync(b) && fs.readFileSync(a).equals(fs.readFileSync(b));
    if (same) continue;
    if (check) {
      problems.push(path.relative(ROOT, b));
      continue;
    }
    if (!fs.existsSync(a)) fs.rmSync(b);
    else {
      fs.mkdirSync(path.dirname(b), { recursive: true });
      fs.copyFileSync(a, b);
    }
  }
}

if (check) {
  if (problems.length > 0) {
    console.error(
      `content:check: the copy differs from ${SOURCE}; run npm run content:sync\n  ${problems.join("\n  ")}`,
    );
    process.exit(1);
  }
  console.log("content:check: the copy equals the source");
} else {
  let commit = null;
  let dirty = null;
  try {
    commit = execFileSync("git", ["-C", SOURCE, "rev-parse", "HEAD"], {
      encoding: "utf8",
      stdio: ["ignore", "pipe", "ignore"],
    }).trim();
    dirty =
      execFileSync("git", ["-C", SOURCE, "status", "--porcelain"], {
        encoding: "utf8",
        stdio: ["ignore", "pipe", "ignore"],
      }).trim() !== "";
  } catch {
    /* not a git checkout, or no commit yet */
  }
  const stamp = JSON.stringify({ source: "tda-docs-content", commit, dirty }, null, 2) + "\n";
  const stampPath = path.join(ROOT, STAMP);
  if (!fs.existsSync(stampPath) || fs.readFileSync(stampPath, "utf8") !== stamp)
    fs.writeFileSync(stampPath, stamp);
  console.log(
    `content:sync: copied from ${SOURCE}${commit ? ` at ${commit.slice(0, 8)}${dirty ? " (uncommitted changes)" : ""}` : ""}`,
  );
}
