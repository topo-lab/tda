/**
 * The Rust half of the API reference: a crate item read from the crate's source (rust/tda-core/src), by its
 * path below `topolab_tda` as rust-mapping.json writes it (`rips::rips_from_points`,
 * `complex::Complex::flag_from_points`, `persistence::Diagram`). Per item: its declaration as the source writes it
 * (a function's signature; a struct's or an enum's public shape), the summary of its documentation (the first
 * paragraph, as rustdoc shows it in a module's item list), the text of its `# Errors` section, and, for a function
 * that takes an options struct, that struct's fields with their documentation and defaults.
 *
 * An item is looked for in its module's files (the module's own file, then every file below it, where an item
 * re-exported by the module is defined); a method in an inherent `impl` of its type there.
 */
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";

export const CRATE_SRC = fileURLToPath(new URL("../../../rust/tda-core/src", import.meta.url));

const files = new Map();
const source = (file) => {
  if (!files.has(file)) files.set(file, fs.readFileSync(file, "utf8"));
  return files.get(file);
};

/** The .rs files of a module: its own file first, then every file below its directory. */
function moduleFiles(module) {
  const dir = path.join(CRATE_SRC, ...module);
  const own = module.length
    ? [path.join(CRATE_SRC, ...module.slice(0, -1), `${module.at(-1)}.rs`), path.join(dir, "mod.rs")]
    : [path.join(CRATE_SRC, "lib.rs")];
  const out = own.filter((f) => fs.existsSync(f));
  const walk = (d) => {
    if (!fs.existsSync(d) || !fs.statSync(d).isDirectory()) return;
    for (const name of fs.readdirSync(d).sort()) {
      const f = path.join(d, name);
      if (fs.statSync(f).isDirectory()) walk(f);
      else if (name.endsWith(".rs") && !out.includes(f)) out.push(f);
    }
  };
  if (module.length) walk(dir);
  return out;
}

/** Every .rs file of the crate. */
function crateFiles() {
  const out = [];
  const walk = (d) => {
    for (const name of fs.readdirSync(d).sort()) {
      const f = path.join(d, name);
      if (fs.statSync(f).isDirectory()) walk(f);
      else if (name.endsWith(".rs")) out.push(f);
    }
  };
  walk(CRATE_SRC);
  return out;
}

/** The index of the bracket that closes the one at `open`. */
function closing(src, open) {
  const pairs = { "(": ")", "{": "}", "[": "]" };
  const close = pairs[src[open]];
  let depth = 0;
  for (let i = open; i < src.length; i++) {
    if (src[i] === src[open]) depth++;
    else if (src[i] === close && --depth === 0) return i;
  }
  throw new Error(`unbalanced ${src[open]} at ${open}`);
}

/** The `///` lines right above the line that starts at `at` (attributes skipped), without their markers. */
function docAbove(src, at) {
  const lines = src.slice(0, at).split("\n");
  lines.pop(); // the item's own line, up to the item
  const doc = [];
  for (let i = lines.length - 1; i >= 0; i--) {
    const line = lines[i].trim();
    if (line.startsWith("///")) doc.unshift(line.replace(/^\/\/\/ ?/, ""));
    else if (line.startsWith("#[") || line.startsWith("#![") || (doc.length === 0 && line === "")) continue;
    else if (/^[\])]*,?$/.test(line) && line)
      continue; // the end of a multi-line attribute
    else break;
  }
  return doc.join("\n");
}

/** Rustdoc Markdown as the site's: intra-doc links as code, links to crate paths as their text. */
export function fromRustdoc(md) {
  return md
    .replace(/\[(`[^`]+`)\]\((?!https?:)[^)]*\)/g, "$1")
    .replace(/\[(`[^`]+`)\](?!\()/g, "$1")
    .replace(/\[([^\]`]+)\]\((?!https?:)[^)]*\)/g, "$1")
    .trim();
}

/** The summary (the first paragraph) and the `# Errors` section of a doc comment. */
function sections(doc) {
  const paragraphs = doc.split(/\n\s*\n/);
  const summary = fromRustdoc(paragraphs[0] ?? "").replace(/\s*\n\s*/g, " ");
  const at = doc.search(/^# Errors\s*$/m);
  let errors = "";
  if (at >= 0) {
    const rest = doc.slice(at).split("\n").slice(1).join("\n");
    const end = rest.search(/^# /m);
    errors = fromRustdoc(end >= 0 ? rest.slice(0, end) : rest).replace(/\s*\n\s*/g, " ");
  }
  return { summary, errors };
}

/** A function's signature from `pub fn` to its body, its lines unindented. */
function signature(src, at) {
  const open = src.indexOf("(", at);
  const close = closing(src, open);
  const body = src.indexOf("{", close);
  const text = src.slice(at, body).trimEnd();
  const lines = text.split("\n");
  const indent = /^ */.exec(src.slice(src.lastIndexOf("\n", at) + 1, at))[0].length;
  return lines.map((l, i) => (i === 0 ? l : l.slice(Math.min(indent, /^ */.exec(l)[0].length)))).join("\n");
}

/** The argument names and types of a signature. */
function argsOf(sig) {
  const open = sig.indexOf("(");
  const inner = sig.slice(open + 1, closing(sig, open));
  return [...inner.matchAll(/(?:^|,)\s*([a-z_][a-z0-9_]*)\s*:\s*([^,]+(?:<[^>]*>[^,]*)?)/g)].map((m) => ({
    name: m[1],
    type: m[2].trim(),
  }));
}

/** The public fields of a struct body, with their documentation. */
function fieldsOf(body) {
  const out = [];
  for (const m of body.matchAll(/^([ \t]*)pub ([a-z_][a-z0-9_]*): ([^\n]+?),?[ \t]*$/gm)) {
    const doc = docAbove(body, m.index + m[1].length);
    out.push({ name: m[2], type: m[3], doc: fromRustdoc(doc).replace(/\s*\n\s*/g, " ") });
  }
  return out;
}

/** The values of `impl Default for NAME` (`threshold: f64::INFINITY` → `f64::INFINITY`). */
function defaultsOf(src, name) {
  const impl = new RegExp(`\\nimpl Default for ${name} \\{`).exec(src);
  if (!impl) return null;
  const body = src.slice(impl.index, closing(src, src.indexOf("{", impl.index + 1)));
  const out = {};
  for (const m of body.matchAll(/^\s+([a-z_0-9]+): ([^\n]+),$/gm)) out[m[1]] = m[2];
  return out;
}

/**
 * The error type of a function that returns a `Result`: its path below the crate and its rustdoc page. `Error`
 * is the module's own `Error` when the module declares one, the crate's otherwise.
 */
function errorOf(decl, module) {
  const m = /->\s*Result<[\s\S]*,\s*(?:crate::)?([A-Z]\w*)>\s*$/.exec(decl);
  if (!m) return null;
  const name = m[1];
  for (const file of moduleFiles(module)) {
    const src = source(file);
    const at = new RegExp(`^pub (enum|struct) ${name}\\b`, "m").exec(src);
    if (!at) continue;
    // A type declared in a private submodule is re-exported by the module: its page is the module's, under
    // the name the module gives it (`pub use error::OtError as DistanceError;`).
    const own = moduleFiles(module)[0];
    const alias = own && new RegExp(`^pub use [\\w:]*\\b${name} as (\\w+);`, "m").exec(source(own));
    const shown = alias?.[1] ?? name;
    return {
      path: [...module, shown].join("::"),
      page: `${[...module, ""].join("/")}${at[1]}.${shown}.html`,
    };
  }
  if (name === "Error") return { path: "Error", page: "enum.Error.html" };
  throw new Error(`rust-source: no error type ${name} for ${module.join("::")}`);
}

const cache = new Map();

/** The item at `itemPath` below `topolab_tda`; throws when the source has no such public item. */
export function rustItem(itemPath) {
  if (cache.has(itemPath)) return cache.get(itemPath);
  const parts = itemPath.split("::");
  const method = parts.length >= 2 && /^[A-Z]/.test(parts.at(-2)) && /^[a-z_]/.test(parts.at(-1));
  const module = parts.slice(0, method ? -2 : -1);
  const owner = method ? parts.at(-2) : null;
  const name = parts.at(-1);
  let found = null;
  // A method may be defined in an inherent `impl` in another module of the crate.
  const files = method ? [...new Set([...moduleFiles(module), ...crateFiles()])] : moduleFiles(module);
  for (const file of files) {
    const src = source(file);
    if (method) {
      for (const impl of src.matchAll(new RegExp(`^impl(?:<[^>\\n]*>)? ${owner}(?:<[^>\\n]*>)? \\{`, "gm"))) {
        const open = impl.index + impl[0].length - 1;
        const end = closing(src, open);
        const fn = new RegExp(`^    pub (?:const )?fn ${name}\\b`, "m").exec(src.slice(open, end));
        if (!fn) continue;
        const at = open + fn.index + 4;
        found = { kind: "method", src, at, decl: signature(src, at) };
        break;
      }
    } else {
      const fn = new RegExp(`^pub (?:const )?fn ${name}\\b`, "m").exec(src);
      const st = new RegExp(`^pub struct ${name}\\b`, "m").exec(src);
      const en = new RegExp(`^pub enum ${name}\\b`, "m").exec(src);
      if (fn) found = { kind: "fn", src, at: fn.index, decl: signature(src, fn.index) };
      else if (st) {
        const open = src.indexOf("{", st.index);
        const semi = src.indexOf(";", st.index);
        const fields = semi >= 0 && semi < open ? [] : fieldsOf(src.slice(open + 1, closing(src, open)));
        const head = src.slice(st.index, semi >= 0 && semi < open ? semi : open).trim();
        const all = semi >= 0 && semi < open ? "" : src.slice(open + 1, closing(src, open));
        const hidden = /^\s*(?!pub\b)[a-z_][a-z0-9_]*\s*:/m.test(all.replace(/^\s*\/\/.*$/gm, ""));
        const decl =
          semi >= 0 && semi < open
            ? `${head};`
            : `${head} {\n${fields.map((f) => `    pub ${f.name}: ${f.type},`).join("\n")}${hidden ? `${fields.length ? "\n" : ""}    /* private fields */` : ""}\n}`;
        found = { kind: "struct", src, at: st.index, decl, fields };
      } else if (en) {
        const open = src.indexOf("{", en.index);
        const body = src.slice(open + 1, closing(src, open));
        const variants = [...body.matchAll(/^    ([A-Z][A-Za-z0-9]*)/gm)].map((m) => m[1]);
        found = { kind: "enum", src, at: en.index, decl: `pub enum ${name} { ${variants.join(", ")} }` };
      }
    }
    if (found) break;
  }
  if (!found) throw new Error(`rust-source: no public item ${itemPath} in rust/tda-core/src`);
  const { summary, errors } = sections(docAbove(found.src, found.at));
  const item = { path: itemPath, kind: found.kind, decl: found.decl, summary, errors, fields: found.fields };
  item.error = errorOf(found.decl, module);
  if (found.kind === "fn" || found.kind === "method") {
    item.args = argsOf(found.decl);
    // An options struct among the arguments: its fields and defaults.
    const opts = item.args.find((a) => /^&?\s*([A-Z]\w*Options)$/.test(a.type));
    if (opts) {
      const type = /([A-Z]\w*Options)$/.exec(opts.type)[1];
      for (const file of moduleFiles(module)) {
        const src = source(file);
        const st = new RegExp(`^pub struct ${type}\\b`, "m").exec(src);
        if (!st) continue;
        const open = src.indexOf("{", st.index);
        const fields = fieldsOf(src.slice(open + 1, closing(src, open)));
        let defaults = defaultsOf(src, type);
        if (!defaults) for (const f of moduleFiles(module)) defaults ??= defaultsOf(source(f), type);
        item.options = { arg: opts.name, type, fields, defaults };
        break;
      }
    }
  }
  cache.set(itemPath, item);
  return item;
}
