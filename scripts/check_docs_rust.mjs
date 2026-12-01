#!/usr/bin/env node
/**
 * Every ```rust block of the docs site (docs-site/src/content/docs) compiles and runs against the crate
 * topolab-tda at this commit (rust/tda-core), and prints what its comments say. The API reference pages
 * (api/, written by docs-site/scripts/gen-reference.mjs) show the crate's declarations, not programs: their
 * items are checked against rustdoc below instead.
 *
 * Each block becomes one binary of a temporary crate with a path dependency on rust/tda-core and the
 * workspace's Cargo.lock, built offline. A block without `fn main` is the body of
 * `fn main() -> Result<(), Box<dyn std::error::Error>>`. A `println!(…); // value` line (or a `// value`
 * line right after it) is the line that println writes; every println of a block has one.
 *
 * And every Rust item the API reference links (docs-site/src/tda-docs/reference/rust-mapping.json) is a page,
 * or an anchor of a page, of the crate's rustdoc (`cargo doc`), the path docs.rs serves it at.
 *
 *   node scripts/check_docs_rust.mjs
 *
 * Needs cargo (RUSTUP_TOOLCHAIN as scripts/ci-local.sh selects it) and the crates of rust/Cargo.lock in
 * cargo's cache (any build of rust/ fetches them).
 */
import { execFileSync, spawnSync } from 'node:child_process';
import { copyFileSync, mkdirSync, mkdtempSync, readdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, relative } from 'node:path';
import { fileURLToPath } from 'node:url';

const ROOT = fileURLToPath(new URL('..', import.meta.url));
const DOCS = join(ROOT, 'docs-site/src/content/docs');

function pages(dir) {
  return readdirSync(dir, { withFileTypes: true }).flatMap((e) => {
    const p = join(dir, e.name);
    if (e.isDirectory()) return pages(p);
    return /\.mdx?$/.test(e.name) ? [p] : [];
  });
}

/** The ```rust blocks of a page, with their first line number. */
export function rustBlocks(text) {
  const lines = text.split('\n');
  const out = [];
  for (let i = 0; i < lines.length; i++) {
    if (lines[i] !== '```rust') continue;
    let j = i + 1;
    while (j < lines.length && lines[j] !== '```') j++;
    out.push({ line: i + 2, code: lines.slice(i + 1, j).join('\n') });
    i = j;
  }
  return out;
}

/** What each println of a block writes, from its comment. */
export function expectedPrints(code) {
  const lines = code.split('\n');
  const out = [];
  lines.forEach((line, k) => {
    if (!/^\s*println!\(/.test(line)) return;
    const m = /\);\s+\/\/ (.*)$/.exec(line);
    if (m) out.push(m[1]);
    else if (/^\s*\/\/ /.test(lines[k + 1] ?? '')) out.push(lines[k + 1].trim().slice(3));
    else throw new Error(`println without a comment saying what it prints: ${line.trim()}`);
  });
  return out;
}

const blocks = pages(DOCS)
  .filter((p) => !relative(DOCS, p).startsWith('api/'))
  .sort()
  .flatMap((p) => rustBlocks(readFileSync(p, 'utf8')).map((b) => ({ ...b, page: relative(DOCS, p) })));
if (blocks.length === 0) {
  console.error('check_docs_rust: no ```rust block in the docs');
  process.exit(1);
}

const work = mkdtempSync(join(tmpdir(), 'tda-docs-rust-'));
mkdirSync(join(work, 'src/bin'), { recursive: true });
writeFileSync(
  join(work, 'Cargo.toml'),
  `[package]\nname = "tda-docs-examples"\nversion = "0.0.0"\nedition = "2021"\npublish = false\n\n` +
    `[dependencies]\ntopolab-tda = { path = ${JSON.stringify(join(ROOT, 'rust/tda-core'))} }\n\n[workspace]\n`,
);
// The workspace's lock: the same versions of every dependency as the crate's own tests.
copyFileSync(join(ROOT, 'rust/Cargo.lock'), join(work, 'Cargo.lock'));
blocks.forEach((b, k) => {
  const body = /\bfn main\b/.test(b.code)
    ? b.code
    : `fn main() -> Result<(), Box<dyn std::error::Error>> {\n${b.code}\nOk(())\n}\n`;
  writeFileSync(join(work, `src/bin/block_${k}.rs`), body);
});

let failed = 0;
try {
  execFileSync('cargo', ['build', '--offline', '--release', '--bins', '--quiet'], { cwd: work, stdio: 'inherit' });
  blocks.forEach((b, k) => {
    const name = `${b.page}:${b.line}`;
    const run = spawnSync(join(work, `target/release/block_${k}`), { encoding: 'utf8' });
    const expected = expectedPrints(b.code);
    const got = run.stdout.split('\n').filter((l, i, all) => i < all.length - 1 || l !== '');
    if (run.status !== 0) {
      failed++;
      console.error(`FAIL ${name}: exit ${run.status}\n${run.stderr}`);
    } else if (JSON.stringify(got) !== JSON.stringify(expected)) {
      failed++;
      console.error(`FAIL ${name}:\n  printed  ${JSON.stringify(got)}\n  comments ${JSON.stringify(expected)}`);
    } else console.log(`ok ${name}`);
  });
  // The rustdoc pages the API reference links.
  const mapping = JSON.parse(readFileSync(join(ROOT, 'docs-site/src/tda-docs/reference/rust-mapping.json'), 'utf8'));
  execFileSync('cargo', ['doc', '--offline', '--locked', '--no-deps', '-p', 'topolab-tda', '--quiet'], {
    cwd: join(ROOT, 'rust'),
    stdio: 'inherit',
    env: { ...process.env, CARGO_TARGET_DIR: join(work, 'doc-target') },
  });
  const doc = join(work, 'doc-target/doc/topolab_tda');
  const items = [...new Set([...JSON.stringify(mapping).matchAll(/\[\[([\w:]+)\]\]/g)].map((m) => m[1]))];
  let linked = 0;
  for (const item of items) {
    const target = mapping.docs[item];
    const [file, anchor] = (target ?? '').split('#');
    let html = null;
    try {
      html = target ? readFileSync(join(doc, file), 'utf8') : null;
    } catch {}
    if (!html || (anchor && !html.includes(`id="${anchor}"`))) {
      failed++;
      console.error(`FAIL rust-mapping.json: ${item} -> ${target ?? '(no path)'} is not in the crate's rustdoc`);
    } else linked++;
  }
  console.log(`check_docs_rust: ${linked} of ${items.length} Rust items of the API reference are in the rustdoc`);
} finally {
  rmSync(work, { recursive: true, force: true });
}
console.log(`check_docs_rust: ${blocks.length} blocks ran; ${failed} failure(s)`);
process.exit(failed ? 1 : 0);
