#!/usr/bin/env node
/**
 * The API reference: one entry per function or type, for the three packages at once, written to
 * src/content/docs/api/ (committed) with the redirects of the earlier reference URLs
 * (src/tda-docs/reference/redirects.json) and the index of the entries (src/tda-docs/reference/entries.json,
 * read by the guides' language notes).
 *
 * Sources: the npm package's TypeScript declarations (scripts/reference/ts-model.mjs, the vendored
 * package), the Python package's docstrings and signatures (src/tda-docs/reference/python.json, written by
 * scripts/python_api_model.py at the repository root from the installed package) and the Rust items behind
 * each function (src/tda-docs/reference/rust-mapping.json, checked against the crate's rustdoc by
 * scripts/check_docs_rust.mjs). Each entry shows its signature in the reader's language (the
 * language-panel markup of src/styles/language.css); its text comes from the npm documentation comment in
 * JavaScript and Rust, from the docstring in Python.
 *
 *   node scripts/gen-reference.mjs          write the pages
 *   node scripts/gen-reference.mjs --check  exit 1 if a committed file differs
 *
 * test/unit/reference.test.ts runs the check and compares the two packages (scripts/reference/pair.mjs).
 */
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { tsModel } from "./reference/ts-model.mjs";
import { pairParameters, snake, tsDefault, pyToJsValue } from "./reference/pair.mjs";

const SITE = fileURLToPath(new URL("..", import.meta.url));
export const PACKAGE_SRC = path.join(SITE, "node_modules/@topolab/tda/src");
const REFERENCE = path.join(SITE, "src/tda-docs/reference");
const OUT = path.join(SITE, "src/content/docs/api");
const DOCS_RS = "https://docs.rs/topolab-tda/latest/topolab_tda/";

const camel = (s) => s.replace(/_([a-z0-9])/g, (_, c) => c.toUpperCase());

/**
 * The pages, their sections, and the functions in each, as the npm package's README groups them. A function
 * of an entry point in no section, or in two, is an error; every type that is not a function's options
 * object is on the Types page of its entry point.
 */
export const PAGES = [
  {
    slug: "loading",
    module: "@topolab/tda",
    title: "Loading and data",
    description:
      "load, unload, isLoaded and version; pointCloud, materialize and flatten, in JavaScript, Python and Rust.",
    sections: [
      {
        title: "Loading",
        text: "One WebAssembly module per thread in JavaScript: `load()` once, then plain calls; every function that needs the module throws an `Error` until `load()` resolves. `pointCloud`, `materialize`, `flatten`, `insertOp` and `removeOp` are plain TypeScript and need none. Python imports its compiled module with the package, and the crate is linked into the program: neither loads anything.",
        names: ["load", "unload", "isLoaded", "version"],
      },
      { title: "Point clouds and objects", names: ["pointCloud", "materialize", "flatten"] },
    ],
  },
  {
    slug: "complexes",
    module: "@topolab/tda",
    title: "Complexes",
    description:
      "The filtered complexes: Rips, Čech, Delaunay–Čech, alpha, coupled alpha, witness, k-fold cover, ellipsoid, wing, box and cubical, in JavaScript, Python and Rust.",
    sections: [
      {
        title: "Builders",
        text: "Each returns a filtered complex with the scale its values measure (`Complex`), simplices in the documented order: value, then dimension, then lexicographic on the increasing vertex lists, each simplex listing its vertices in increasing order. Read the scale before comparing values across builders.",
        names: [
          "ripsComplex",
          "cechComplex",
          "delaunayCechComplex",
          "alphaComplex",
          "coupledAlphaComplex",
          "witnessComplex",
          "kFoldCoverComplex",
          "ellipsoidRipsComplex",
          "ellipsoidCechComplex",
          "wingComplex",
          "boxFiltration",
          "cubicalComplex",
        ],
      },
      { title: "Shapes for drawing", names: ["ellipsoids", "wings"] },
    ],
  },
  {
    slug: "persistence",
    module: "@topolab/tda",
    title: "Persistence",
    description:
      "Persistence diagrams of complexes, point clouds and images, zigzag persistence, vineyards and volume-optimal cycles, in JavaScript, Python and Rust.",
    sections: [
      {
        title: "Diagrams",
        text: "Each returns a diagram: `pairs[k]`, the pairs of Hₖ, with its `scale` and `coeff`. A builder's persistence function builds and reduces in one call and takes the builder's options plus `coeff`, `complex` and `minPersistence`.",
        names: [
          "persistence",
          "ripsPersistence",
          "cechPersistence",
          "alphaPersistence",
          "kFoldCoverPersistence",
          "ellipsoidRipsPersistence",
          "ellipsoidCechPersistence",
          "wingPersistence",
          "boxFiltrationPersistence",
          "cubicalPersistence",
        ],
      },
      { title: "Zigzag persistence", names: ["zigzagPersistence", "insertOp", "removeOp"] },
      { title: "Vineyards", names: ["vineyard", "cubicalVineyard", "ripsVineyard"] },
      { title: "Volume-optimal cycles", names: ["volumeOptimalCycles"] },
    ],
  },
  {
    slug: "diagrams",
    module: "@topolab/tda",
    title: "Reading diagrams",
    description:
      "Betti numbers and curves, persistence landscapes and images, and the bottleneck and Wasserstein distances, in JavaScript, Python and Rust.",
    sections: [
      {
        title: "Betti numbers and vectorizations",
        text: "Functions of one diagram, or of one homology dimension's pairs (`D.pairs[k]`).",
        names: ["bettiNumbers", "bettiCurve", "persistenceLandscape", "persistenceImage"],
      },
      {
        title: "Distances",
        text: "The distances between two diagrams of one dimension, exact, with the matching.",
        names: ["diagramWasserstein", "diagramBottleneck"],
      },
    ],
  },
  {
    slug: "two-parameter",
    module: "@topolab/tda",
    title: "Two-parameter persistence",
    description:
      "Minimal presentations, bigraded Betti numbers, barcodes along lines, coarsening and RIVET's input files, in JavaScript, Python and Rust.",
    sections: [
      {
        title: "Presentations",
        text: "Persistent homology over two parameters at once, over Z/2. A module is carried by its minimal presentation (`Presentation`): `functionRipsPresentation`, `degreeRipsPresentation`, `bifiltrationPresentation` and `firepPresentation` compute one; `bigradedBetti` and `fiberedBarcode` read it, and `coarsenPresentation` coarsens it onto a grid as RIVET does. `parseRivetInput` reads a RIVET input file and `rivetPresentation` computes its module. The augmented arrangement, for many barcodes along lines, is on the [Experimental](/api/experimental/) page.",
        names: [
          "functionRipsPresentation",
          "degreeRipsPresentation",
          "bifiltrationPresentation",
          "bigradedBetti",
          "fiberedBarcode",
          "coarsenPresentation",
          "firepPresentation",
          "parseRivetInput",
          "rivetPresentation",
        ],
      },
    ],
  },
  {
    slug: "ladder",
    module: "@topolab/tda/ladder",
    title: "Commutative ladders",
    description:
      "The commutative ladders of @topolab/tda/ladder and topolab_tda.ladder: ladder filtrations, interval approximations, CL(4) decompositions.",
    sections: [
      {
        title: "Loading",
        text: "In JavaScript, a WebAssembly module of its own (`@topolab/tda/ladder.wasm`), loaded apart from the root's.",
        names: ["load", "unload", "isLoaded", "version"],
      },
      {
        title: "Ladder filtrations",
        names: [
          "ripsThinningLadder",
          "flattenLadderFiltration",
          "intervalApproximation",
          "connectedPersistenceDiagram",
          "intervalName",
          "decomposeCL4",
          "courseRank",
          "cl4Catalogue",
          "clnCatalogue",
        ],
      },
      { title: "Types", types: true },
    ],
  },
  {
    slug: "experimental",
    module: "@topolab/tda/experimental",
    title: "Experimental",
    description:
      "Prepared complexes and the augmented arrangement of @topolab/tda/experimental and topolab_tda.experimental.",
    sections: [
      {
        title: "Prepared complexes and the augmented arrangement",
        text: "Experimental: may change or go away in any release. Each handle holds native memory: in JavaScript until `dispose()` or `unload()`, in Python until its `with` block ends, `dispose()` is called, or it is collected.",
        names: ["prepareComplex", "augmentedArrangement"],
      },
      { title: "Types", types: true },
    ],
  },
  {
    slug: "types",
    module: "@topolab/tda",
    title: "Types",
    description:
      "The inputs and results of topolab TDA: complexes, diagrams, representatives, vineyards, presentations, as TypeScript interfaces and Python classes.",
    sections: [
      {
        title: "Types",
        text: "The npm package's results are plain objects of typed arrays, numbers, strings and booleans; the Python package's are frozen dataclasses of NumPy arrays, numbers and strings with the same fields in snake_case. A function's options object is documented with the function.",
        types: true,
      },
    ],
  },
];

/** The modules of each entry point, in the three languages. */
const MODULES = {
  "@topolab/tda": { python: "topolab_tda", rust: "topolab_tda" },
  "@topolab/tda/ladder": { python: "topolab_tda.ladder", rust: null },
  "@topolab/tda/experimental": { python: "topolab_tda.experimental", rust: null },
};

/** Python errors and the npm errors of the same refusal (python/tests/test_oracle.py compares them). */
const ERRORS = {
  TypeError: "`TypeError`",
  ValueError: "`RangeError`",
  MemoryError: "`RangeError` with `code: 'TOO_LARGE'`",
  RuntimeError: "`Error`",
};

const read = (file) => JSON.parse(fs.readFileSync(path.join(REFERENCE, file), "utf8"));

// ---------------------------------------------------------------------------
// Markup
// ---------------------------------------------------------------------------

const escapeHtml = (s) =>
  s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
const LABELS = { javascript: "JavaScript", python: "Python", rust: "Rust" };

/** One block per language, shown by the reader's choice (all three, labelled, under "All"). */
function panels(blocks) {
  const out = ['<div class="lang-panels">', ""];
  for (const [lang, md] of Object.entries(blocks)) {
    out.push(
      `<div class="lang-panel" data-lang="${lang}">`,
      "",
      `<p class="lang-label">${LABELS[lang]}</p>`,
      "",
      md,
      "",
      "</div>",
      "",
    );
  }
  out.push("</div>");
  return out.join("\n");
}

/** Text in JavaScript (also shown for Rust) and in Python. */
function texts(js, py) {
  if (js === py) return js;
  const out = [];
  if (js) out.push('<div class="lang-text" data-lang="javascript rust">', "", js, "", "</div>");
  if (py) out.push('<div class="lang-text" data-lang="python">', "", py, "", "</div>");
  return out.join("\n");
}

/** Inline text in JavaScript and in Python (a table cell, a heading). */
function inline(js, py) {
  if (js === py) return js;
  return `<span class="lang-js">${js || "—"}</span><span class="lang-py">${py || "—"}</span>`;
}

const oneLine = (md) => md.replace(/\s*\n\s*/g, " ").trim();
const cell = (md) => oneLine(md).replace(/\|/g, "\\|");
const code = (s) => (s.includes("`") ? `\`\` ${s} \`\`` : `\`${s}\``);

/** The first sentence of a text, for the index. */
function firstSentence(md) {
  const para = oneLine(md.split(/\n\s*\n/)[0] ?? "");
  const re = /\.\s+(?=[A-Z(`'"])/g;
  let m;
  while ((m = re.exec(para)) !== null) {
    const before = para.slice(0, m.index);
    const open = (before.match(/\(/g) ?? []).length - (before.match(/\)/g) ?? []).length;
    if (
      open === 0 &&
      (before.match(/`/g) ?? []).length % 2 === 0 &&
      !/\b(?:e\.g|i\.e|cf|vs|[A-Z])$/.test(before)
    )
      return `${before}.`;
  }
  return para;
}

// ---------------------------------------------------------------------------
// The model: every entry, its page and anchor
// ---------------------------------------------------------------------------

export function model() {
  const ts = tsModel(PACKAGE_SRC);
  const python = read("python.json");
  const rust = read("rust-mapping.json");
  const pages = [];
  /** name (JavaScript, or Python for a Python-only entry) per entry point → { page, id }. */
  const where = new Map();

  for (const page of PAGES) {
    const mod = ts.find((m) => m.specifier === page.module);
    const pyMod = python.modules.find((m) => m.module === MODULES[page.module].python);
    const jsByName = new Map(mod.exports.map((e) => [e.name, e]));
    const pyByName = new Map(pyMod.entries.map((e) => [e.name, e]));
    const options = new Set(
      mod.exports.filter((e) => e.kind === "function" && e.options).map((e) => e.options.type),
    );
    const sections = page.sections.map((section) => {
      let entries;
      if (section.types) {
        const js = mod.exports.filter((e) => e.kind !== "function" && !options.has(e.name));
        const jsNames = new Set(js.map((e) => e.name));
        const pyOnly = pyMod.entries.filter((e) => e.kind !== "function" && !jsByName.has(e.name));
        entries = [
          ...js.map((e) => ({ kind: "type", js: e, py: pyByName.get(e.name) })),
          ...pyOnly.filter((e) => !jsNames.has(e.name)).map((e) => ({ kind: "type", js: undefined, py: e })),
        ];
      } else {
        entries = section.names.map((name) => {
          const js = jsByName.get(name);
          if (!js || js.kind !== "function") throw new Error(`${page.module} has no function ${name}`);
          return { kind: "function", js, py: pyByName.get(snake(name)) };
        });
      }
      for (const e of entries) {
        e.id = e.js?.name ?? e.py.name;
        e.module = page.module;
        e.rust = e.kind === "function" ? rustOf(rust, page.module, e.id) : rust.types[e.id];
        const key = `${page.module} ${e.id}`;
        if (where.has(key)) throw new Error(`${key} is on two pages`);
        where.set(key, { page: page.slug, id: e.id });
      }
      return { ...section, entries };
    });
    pages.push({ ...page, sections });
  }
  // Every function in a section; every type on a Types page.
  for (const mod of ts) {
    for (const e of mod.exports) {
      const folded = mod.exports.some((f) => f.kind === "function" && f.options?.type === e.name);
      if (!folded && !where.has(`${mod.specifier} ${e.name}`))
        throw new Error(
          `${mod.specifier} ${e.name} is on no page: add it to PAGES in scripts/gen-reference.mjs`,
        );
    }
  }
  return { ts, python, rust, pages, where };
}

function rustOf(rust, module, name) {
  if (module === "@topolab/tda/ladder") return rust.ladder;
  const r = rust[name];
  if (!r) throw new Error(`rust-mapping.json has no entry for ${name}`);
  return r;
}

// ---------------------------------------------------------------------------
// Rendering
// ---------------------------------------------------------------------------

function renderer({ rust, where }) {
  /** `[[X]]` (an npm doc comment's {@link X}) as a link to X's entry, or as code. */
  const links = (md, module) =>
    md.replace(/\[\[([\w.]+)\]\]/g, (_, name) => {
      const [head] = name.split(".");
      const at = where.get(`${module} ${head}`) ?? where.get(`@topolab/tda ${head}`);
      return at ? `[${code(name)}](/api/${at.page}/#${at.id})` : code(name);
    });
  /** `[[rips::rips_from_points]]` as a link to its page on docs.rs. */
  const rustLinks = (md) =>
    md.replace(/\[\[([\w:]+)\]\]/g, (_, item) => {
      const doc = rust.docs[item];
      if (!doc) throw new Error(`rust-mapping.json: no docs path for ${item}`);
      return `[${code(item)}](${DOCS_RS}${doc})`;
    });
  /** An npm type as code, each type name of the package linked to its entry. */
  const typeLinks = (type, module) =>
    type
      .split(/(\b[A-Z]\w*\b)/)
      .filter(Boolean)
      .map((part) => {
        const at =
          /^[A-Z]\w*$/.test(part) && (where.get(`${module} ${part}`) ?? where.get(`@topolab/tda ${part}`));
        if (at) return `[${code(part)}](/api/${at.page}/#${at.id})`;
        const m = /^(\s*)(.*?)(\s*)$/s.exec(part);
        return m[2] ? `${m[1]}${code(m[2])}${m[3]}` : part;
      })
      .join("");
  /** Python text shown in JavaScript: the names of the function's parameters and literals in their npm spelling. */
  const toJs = (md, names) =>
    md.replace(/`([^`]+)`/g, (whole, inner) => {
      const out = inner
        .replace(/\b[a-z][a-z0-9]*(?:_[a-z0-9]+)+\b/g, (w) => names.get(w) ?? w)
        .replace(/\binf\b/g, "Infinity")
        .replace(/\bNone\b/g, "undefined")
        .replace(/\bTrue\b/g, "true")
        .replace(/\bFalse\b/g, "false");
      return `\`${out}\``;
    });
  return { links, rustLinks, typeLinks, toJs };
}

function heading(e) {
  const js = e.js?.name;
  const py = e.py?.name;
  return `### ${inline(js ? escapeHtml(js) : "", py ? escapeHtml(py) : "")} {#${e.id}}`;
}

/** Which packages have the entry, when not all three. */
function packages(e) {
  const has = [e.js && "npm", e.py && "Python", e.rust && e.rust.kind !== "none" && "Rust"].filter(Boolean);
  if (e.kind === "type") {
    if (e.js && e.py) return "";
    return e.js ? "In the npm package only." : "In the Python package only.";
  }
  if (has.length === 3) return e.rust.kind === "steps" ? "In Rust in steps: no single function." : "";
  const words = has.length === 1 ? has[0] : `${has.slice(0, -1).join(", ")} and ${has.at(-1)}`;
  return `In ${words} only.`;
}

function renderFunction(e, r) {
  const out = [heading(e), ""];
  const pkg = packages(e);
  if (pkg) out.push(`<p class="ref-packages">${pkg}</p>`, "");
  const rustBlock =
    e.rust.kind === "none"
      ? `Not in the crate. ${r.rustLinks(e.rust.text)}`
      : `${e.rust.kind === "steps" ? "In steps: " : ""}${r.rustLinks(e.rust.text)}.`;
  out.push(
    panels({
      javascript: `\`\`\`ts\n${e.js.signature}\n\`\`\``,
      python: e.py ? `\`\`\`py\n${e.py.signature}\n\`\`\`` : "Not in the Python package.",
      rust: rustBlock,
    }),
    "",
  );
  out.push(texts(r.links(e.js.doc, e.module), e.py ? e.py.doc.text : ""), "");

  // Parameters: the npm positional parameters and options with the Python parameters.
  const rows = pairParameters(e.js, e.py);
  if (rows.length) {
    const names = new Map(rows.filter((x) => x.js && x.py).map((x) => [x.py.name, x.js.name]));
    const opts = e.js.options?.param ?? "opts";
    out.push("| Parameter | Meaning | Default |", "|---|---|---|");
    for (const row of rows) {
      const jsName = row.js ? (row.kind === "option" ? `${opts}.${row.js.name}` : row.js.name) : "";
      const pyName = row.py ? row.py.name : "";
      const jsMeaning = row.js
        ? row.kind === "option"
          ? r.links(row.js.doc, e.module) || code(row.js.type)
          : r.typeLinks(row.js.type, e.module)
        : "";
      const pyMeaning = row.py ? (e.py.doc.parameters[row.py.name] ?? "") : "";
      const pyDefault = row.py ? (row.py.default === null ? "required" : code(row.py.default)) : "";
      let jsDefault = "";
      if (row.js) {
        const optional = row.kind === "option" ? row.js.optional : row.js.optional;
        const stated = row.kind === "option" ? tsDefault(row.js.doc) : undefined;
        jsDefault = !optional
          ? "required"
          : stated !== undefined
            ? code(pyToJsValue(stated, camel))
            : row.py && row.py.default !== null
              ? code(pyToJsValue(row.py.default, camel))
              : "optional";
      }
      out.push(
        `| ${inline(jsName ? code(jsName) : "", pyName ? code(pyName) : "")} | ${inline(cell(jsMeaning), cell(pyMeaning))} | ${inline(jsDefault, pyDefault)} |`,
      );
    }
    out.push("");
  }

  // The result.
  const ret = e.py?.doc.returns[0];
  out.push(
    `**Returns** ${inline(r.typeLinks(e.js.returns, e.module), ret ? `${code(ret.type)}${ret.text ? `: ${oneLine(ret.text)}` : ""}` : "")}`,
    "",
  );

  // Errors, from the docstring's Raises with the npm class of each.
  if (e.py?.doc.raises.length) {
    const names = new Map(rows.filter((x) => x.js && x.py).map((x) => [x.py.name, x.js.name]));
    out.push('<div class="lang-text" data-lang="javascript python">', "", "**Errors**", "");
    for (const err of e.py.doc.raises) {
      const js = ERRORS[err.type] ?? code(err.type);
      out.push(
        `- ${inline(js, code(err.type))}: ${inline(oneLine(r.toJs(err.text, names)), oneLine(err.text))}`,
      );
    }
    out.push("", "</div>", "");
  }
  if (e.rust.kind !== "none")
    out.push(
      '<div class="lang-text" data-lang="rust">',
      "",
      "**Errors** The Rust items return a `Result`: [`topolab_tda::Error`](" +
        DOCS_RS +
        "enum.Error.html) or the builder's own error type, as each item's page says.",
      "",
      "</div>",
      "",
    );

  // References: the citations of both texts.
  const cites = [
    ...new Set(
      [...`${e.js.doc} ${e.py ? JSON.stringify(e.py.doc) : ""}`.matchAll(/\[@([\w-]+)/g)].map((m) => m[1]),
    ),
  ];
  if (cites.length) out.push(`**References** ${cites.map((c) => `[@${c}]`).join(", ")}`, "");
  return out.join("\n");
}

function tsDeclaration(t) {
  if (t.kind === "alias") return `type ${t.name} = ${t.definition};`;
  const head = `interface ${t.name}${t.extends.length ? ` extends ${t.extends.join(", ")}` : ""}`;
  if (!t.properties.length) return `${head} {}`;
  const props = t.properties.map(
    (p) => `  ${p.readonly ? "readonly " : ""}${p.name}${p.optional ? "?" : ""}: ${p.type};`,
  );
  return `${head} {\n${props.join("\n")}\n}`;
}

const NUMPY = {
  Float64Array: "float64 array",
  Float32Array: "float32 array",
  Uint32Array: "uint32 array",
  Int32Array: "int32 array",
  Uint8Array: "uint8 array",
  Uint16Array: "uint16 array",
};

function renderType(e, r) {
  const out = [heading(e), ""];
  const pkg = packages(e);
  if (pkg) out.push(`<p class="ref-packages">${pkg}</p>`, "");
  out.push(
    panels({
      javascript: e.js ? `\`\`\`ts\n${tsDeclaration(e.js)}\n\`\`\`` : "Not in the npm package.",
      python: e.py ? `\`\`\`py\n${e.py.signature}\n\`\`\`` : "Not in the Python package.",
      rust: e.rust
        ? `${r.rustLinks(e.rust)}.`
        : "No type of this name in the crate; its functions return the same data in Rust types (see each function's Rust items).",
    }),
    "",
  );
  out.push(texts(e.js ? r.links(e.js.doc, e.module) : "", e.py ? e.py.doc.text : ""), "");
  const props = e.js?.properties ?? [];
  if (props.length) {
    const pyFields = new Map((e.py?.fields ?? []).map((f) => [f.name, f]));
    const pyMembers = new Map((e.py?.members ?? []).map((m) => [m.name, m]));
    out.push("| Field | Meaning |", "|---|---|");
    for (const p of props) {
      const py = pyFields.get(snake(p.name)) ?? pyMembers.get(snake(p.name));
      const jsMeaning = r.links(p.doc, e.module) || r.typeLinks(p.type, e.module);
      const pyMeaning = py
        ? oneLine(
            (py.text ?? py.doc?.text ?? "") ||
              jsMeaning.replace(
                /`(Float64Array|Float32Array|Uint32Array|Int32Array|Uint8Array|Uint16Array)`/g,
                (_, t) => NUMPY[t],
              ),
          )
        : "";
      out.push(
        `| ${inline(code(p.name + (p.method ? "()" : "")), py ? code(py.name + (py.kind === "method" ? "()" : "")) : "")} | ${inline(cell(jsMeaning), cell(pyMeaning) || (e.py ? "Not in the Python class." : ""))} |`,
      );
    }
    out.push("");
  }
  // Python members the npm interface does not list (a `with` block, `dispose()` on Python handles).
  const extra = (e.py?.members ?? []).filter((m) => !props.some((p) => snake(p.name) === m.name));
  if (extra.length) {
    const lines = extra.map(
      (m) =>
        `- ${code(m.kind === "method" ? m.signature : m.signature)}: ${oneLine(m.text ?? m.doc?.text ?? "")}`,
    );
    out.push('<div class="lang-text" data-lang="python">', "", ...lines, "", "</div>", "");
  }
  return out.join("\n");
}

function renderPage(page, r) {
  const out = ["---", `title: ${page.title}`, `description: ${JSON.stringify(page.description)}`, "---", ""];
  out.push(
    `<!-- Generated by scripts/gen-reference.mjs from the npm package's declarations, the Python package's docstrings (src/tda-docs/reference/python.json) and src/tda-docs/reference/rust-mapping.json. Do not edit: run \`npm run reference\`. -->`,
    "",
  );
  const mods = MODULES[page.module];
  out.push(
    `From ${inline(code(page.module), code(mods.python))}${mods.rust ? "" : '<span class="lang-rust-only"> (no Rust crate counterpart)</span>'}. The signature and the text follow the language chosen above; under "All", every signature is shown.`,
    "",
  );
  for (const section of page.sections) {
    out.push(`## ${section.title}`, "");
    // A camelCase name in a section's text is shown in the reader's language.
    if (section.text)
      out.push(
        section.text.replace(/`([a-z][a-z0-9]*[A-Z][A-Za-z0-9]*)`/g, (_, name) =>
          inline(code(name), code(snake(name))),
        ),
        "",
      );
    for (const e of section.entries)
      out.push(e.kind === "function" ? renderFunction(e, r) : renderType(e, r), "");
  }
  return (
    out
      .join("\n")
      .replace(/\n{3,}/g, "\n\n")
      .trimEnd() + "\n"
  );
}

function renderIndex(m, r) {
  const out = [
    "---",
    "title: API reference",
    'description: "Every function and type of topolab TDA in JavaScript (@topolab/tda), Python (topolab_tda) and Rust (topolab_tda): one entry each, shown in the language you choose."',
    "---",
    "",
    "<!-- Generated by scripts/gen-reference.mjs. Do not edit: run `npm run reference`. -->",
    "",
    "One reference for the three packages. Each function or type has one entry with its signature in the language chosen at the top of the page (JavaScript, Python, Rust, or All), its parameters with their names in that language, its result, its errors and its references. The text of an entry is the npm package's documentation comment in JavaScript and Rust, and the Python package's docstring in Python.",
    "",
    "## Names",
    "",
    "| | JavaScript | Python | Rust |",
    "|---|---|---|---|",
    "| Package | `@topolab/tda` (npm) | `topolab-tda` (PyPI), imported as `topolab_tda` | `topolab-tda` (crates.io), `topolab_tda` |",
    "| Entry points | `@topolab/tda`, `@topolab/tda/ladder`, `@topolab/tda/experimental` | `topolab_tda`, `topolab_tda.ladder`, `topolab_tda.experimental` | the crate's modules, [on docs.rs](https://docs.rs/topolab-tda) |",
    "| Functions | camelCase: `ripsPersistence` | snake_case: `rips_persistence` | per module: `rips::rips_from_points` |",
    "| Options | an object: `{ maxDim: 1 }` | keyword-only arguments: `max_dim=1` | a struct or arguments: `RipsOptions { max_dim: 1, .. }` |",
    "| Scales | `'edgeLength'`, `'squaredRadius'`, … | `'edge_length'`, `'squared_radius'`, … | the values themselves |",
    "",
    "## Errors",
    "",
    "| Refusal | JavaScript | Python | Rust |",
    "|---|---|---|---|",
    "| a value of the wrong type, an unknown option | `TypeError` | `TypeError` | does not compile |",
    "| a value out of range, input the engine refuses (`invalid input: …`), an input over a size limit (`input too large: …`) | `RangeError` | `ValueError` | `Err(Error::InvalidInput)`, `Err(Error::TooLarge)` |",
    "| a request too large to allocate, told before allocating | `RangeError` with `code: 'TOO_LARGE'` | `MemoryError` | `Err(Error::TooLarge)` |",
    "| any other failure inside an engine | `Error` | `RuntimeError` | an error type of the item |",
    "",
    "The messages are the same in JavaScript and Python, with the parameter names of each language; [Getting started](/getting-started/#errors) gives the details per language.",
    "",
  ];
  out.push("## Pages", "");
  for (const page of m.pages) {
    const names = page.sections.flatMap((s) => s.entries);
    out.push(`- [${page.title}](/api/${page.slug}/): ${names.length} entries.`);
  }
  out.push("");
  out.push(
    "## npm, Python and Rust",
    "",
    'Each npm function, its Python name, and the public Rust items the npm package calls for it. A function marked "in steps" has no single Rust function: the npm package calls the items listed in turn. The paths are relative to `topolab_tda`.',
    "",
    "| npm | Python | Rust |",
    "|---|---|---|",
  );
  for (const page of m.pages) {
    for (const section of page.sections) {
      for (const e of section.entries) {
        if (e.kind !== "function") continue;
        const js = `[${code(e.js.name)}](/api/${page.slug}/#${e.id})${page.module === "@topolab/tda" ? "" : ` (${code(page.module.replace("@topolab/tda", ""))})`}`;
        const py = e.py
          ? code(
              page.module === "@topolab/tda"
                ? e.py.name
                : `${MODULES[page.module].python.replace("topolab_tda.", "")}.${e.py.name}`,
            )
          : "none";
        const rs =
          e.rust.kind === "none"
            ? // The entry says why; the table names only another crate that has it.
              /topolab-ot/.test(e.rust.text)
              ? "none: the crate [`topolab-ot`](https://crates.io/crates/topolab-ot)"
              : "none"
            : `${e.rust.kind === "steps" ? "in steps: " : ""}${r.rustLinks(e.rust.text)}`;
        out.push(`| ${js} | ${py} | ${cell(rs)} |`);
      }
    }
  }
  out.push("");
  out.push(
    "## In the crate only",
    "",
    "Functions of the crate with no npm or Python counterpart:",
    "",
    ...m.rust.rustOnly.map((x) => `- ${x.text}: ${r.rustLinks(x.items)}`),
    "",
  );
  return (
    out
      .join("\n")
      .replace(/\n{3,}/g, "\n\n")
      .trimEnd() + "\n"
  );
}

/**
 * The earlier reference URLs and where each entry is now: the TypeDoc pages of /api/js/ (by their
 * lowercased names; an options interface leads to its function) and the Python reference.
 */
function redirects(m) {
  const out = {};
  const dirs = {
    "@topolab/tda": "core",
    "@topolab/tda/ladder": "ladder",
    "@topolab/tda/experimental": "experimental",
  };
  const kinds = { function: "functions", interface: "interfaces", alias: "type-aliases", class: "classes" };
  out["/api/js/"] = "/api/";
  for (const mod of m.ts) {
    const dir = dirs[mod.specifier];
    const modPage = { core: "/api/", ladder: "/api/ladder/", experimental: "/api/experimental/" }[dir];
    out[`/api/js/${dir}/`] = modPage;
    for (const e of mod.exports) {
      let at = m.where.get(`${mod.specifier} ${e.name}`);
      if (!at) {
        const f = mod.exports.find((x) => x.kind === "function" && x.options?.type === e.name);
        at = m.where.get(`${mod.specifier} ${f.name}`);
      }
      out[`/api/js/${dir}/${kinds[e.kind]}/${e.name.toLowerCase()}/`] = `/api/${at.page}/#${at.id}`;
    }
  }
  out["/python/api/"] = "/api/?lang=python";
  out["/python/getting-started/"] = "/getting-started/?lang=python";
  out["/rust/getting-started/"] = "/getting-started/?lang=rust";
  return Object.fromEntries(Object.entries(out).sort(([a], [b]) => a.localeCompare(b)));
}

/** Every file the generator writes, relative to the site: { path: content }. */
export function generate() {
  const m = model();
  const r = renderer(m);
  const files = {};
  files["src/content/docs/api/index.md"] = renderIndex(m, r);
  for (const page of m.pages) files[`src/content/docs/api/${page.slug}.md`] = renderPage(page, r);
  files["src/tda-docs/reference/redirects.json"] = JSON.stringify(redirects(m), null, 2) + "\n";
  const entries = {};
  for (const [key, at] of [...m.where].sort(([a], [b]) => a.localeCompare(b)))
    entries[key] = `/api/${at.page}/#${at.id}`;
  files["src/tda-docs/reference/entries.json"] = JSON.stringify(entries, null, 2) + "\n";
  return files;
}

function main() {
  const check = process.argv.includes("--check");
  const files = generate();
  const stale = [];
  const wanted = new Set(Object.keys(files));
  for (const [rel, text] of Object.entries(files)) {
    const file = path.join(SITE, rel);
    const current = fs.existsSync(file) ? fs.readFileSync(file, "utf8") : null;
    if (current === text) continue;
    stale.push(rel);
    if (!check) {
      fs.mkdirSync(path.dirname(file), { recursive: true });
      fs.writeFileSync(file, text);
    }
  }
  for (const name of fs.existsSync(OUT) ? fs.readdirSync(OUT) : []) {
    const rel = `src/content/docs/api/${name}`;
    if (!wanted.has(rel)) {
      stale.push(rel);
      if (!check) fs.rmSync(path.join(SITE, rel), { recursive: true });
    }
  }
  if (check && stale.length) {
    console.error(`stale: ${stale.join(", ")}. Run npm run reference in docs-site/.`);
    process.exit(1);
  }
  console.log(check ? "the API reference is current" : `wrote ${stale.length} file(s)`);
}

if (process.argv[1] && fileURLToPath(import.meta.url) === path.resolve(process.argv[1])) main();
