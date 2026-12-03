#!/usr/bin/env node
/**
 * The API reference: one entry per function or type, written for each language on its own, to
 * src/content/docs/api/ (committed), with the redirects of the earlier reference URLs
 * (src/tda-docs/reference/redirects.json) and the anchors of the entries in each language
 * (src/tda-docs/reference/entries.json, read by the guides' language notes).
 *
 * Sources: the npm package's TypeScript declarations (scripts/reference/ts-model.mjs, the vendored
 * package), the Python package's docstrings and signatures (src/tda-docs/reference/python.json, written by
 * scripts/python_api_model.py at the repository root from the installed package), the Rust items behind
 * each function (src/tda-docs/reference/rust-mapping.json, checked against the crate's rustdoc by
 * scripts/check_docs_rust.mjs) and those items' signatures and documentation in the crate's source
 * (scripts/reference/rust-source.mjs). With a language chosen (src/styles/language.css), an entry shows
 * that language only: its name as the heading, its signature, its parameters, its result, its errors and
 * its own text (TypeScript: the doc comment; Python: the docstring; Rust: the rustdoc summary of each item,
 * linked to docs.rs). What a language lacks is said once per section (`lacks` below), and the entry is left
 * out of that language.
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
import { rustItem } from "./reference/rust-source.mjs";
import GithubSlugger from "github-slugger";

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
 *
 * A section's `text` is shown in TypeScript and, with its camelCase names in snake_case, in Python; as an
 * object it is given per language. `lacks` says, per language, why the section's entries that the language
 * does not have are missing: `{names}` is replaced by their names. Without a `lacks.rust`, each function the
 * crate lacks is named with its rust-mapping.json text; any other entry a language lacks without a `lacks` is
 * an error. A page's `lacks` covers every entry of the page (its `rust` only while rust-mapping.json maps none
 * of the page's module).
 */
export const PAGES = [
  {
    slug: "loading",
    module: "@topolab/tda",
    title: "Loading and data",
    description:
      "load, unload, isLoaded and version; pointCloud, materialize and flatten, in TypeScript, Python and Rust.",
    sections: [
      {
        title: "Loading",
        text: {
          typescript:
            "One WebAssembly module per thread: `load()` once, then plain calls; every function that needs the module throws an `Error` until `load()` resolves. `pointCloud`, `materialize`, `flatten`, `insertOp` and `removeOp` are plain TypeScript and need none.",
        },
        lacks: {
          python: "The Python package loads its compiled module on import, so it has no {names}.",
          rust: "The crate is linked into the program and its version is the one Cargo resolves, so it has no {names}.",
        },
        names: ["load", "unload", "isLoaded", "version"],
      },
      {
        title: "Point clouds and objects",
        lacks: {
          rust: "The crate takes a point cloud as a flat row-major `&[f64]` slice with its dimension beside it, and a complex as a [`complex::Complex`](/api/types/#complex::Complex), so it has no {names}.",
        },
        names: ["pointCloud", "materialize", "flatten"],
      },
    ],
  },
  {
    slug: "complexes",
    module: "@topolab/tda",
    title: "Complexes",
    description:
      "The filtered complexes: Rips, Čech, Delaunay–Čech, alpha, coupled alpha, witness, k-fold cover, ellipsoid, wing, box and cubical, in TypeScript, Python and Rust.",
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
      "Persistence diagrams of complexes, point clouds and images, zigzag persistence, vineyards and volume-optimal cycles, in TypeScript, Python and Rust.",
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
      {
        title: "Zigzag persistence",
        lacks: {
          rust: "[`zigzag::zigzag_persistence`](#zigzag::zigzag_persistence) takes the insertions and removals as flat records, so the crate has no {names}.",
        },
        names: ["zigzagPersistence", "insertOp", "removeOp"],
      },
      { title: "Vineyards", names: ["vineyard", "cubicalVineyard", "ripsVineyard"] },
      { title: "Volume-optimal cycles", names: ["volumeOptimalCycles"] },
    ],
  },
  {
    slug: "diagrams",
    module: "@topolab/tda",
    title: "Reading diagrams",
    description:
      "Betti numbers and curves, persistence landscapes and images, and the bottleneck and Wasserstein distances, in TypeScript, Python and Rust.",
    sections: [
      {
        title: "Betti numbers and vectorizations",
        text: "Functions of one diagram, or of one homology dimension's pairs (`D.pairs[k]`).",
        names: ["bettiNumbers", "bettiCurve", "persistenceLandscape", "persistenceImage"],
      },
      {
        title: "Distances",
        text: "The distances between two diagrams of one dimension, exact, with the matching.",
        lacks: {
          rust: "The crate has no {names}: in Rust the distances are in the crate `topolab-ot`, [`persistence::wasserstein`](https://topolab.ai/ot/docs/api/?lang=rust#persistence::wasserstein) and [`persistence::bottleneck`](https://topolab.ai/ot/docs/api/?lang=rust#persistence::bottleneck), the code the npm and Python packages of topolab TDA run.",
        },
        names: ["diagramWasserstein", "diagramBottleneck"],
      },
    ],
  },
  {
    slug: "two-parameter",
    module: "@topolab/tda",
    title: "Two-parameter persistence",
    description:
      "Minimal presentations, bigraded Betti numbers, barcodes along lines, coarsening and RIVET's input files, in TypeScript, Python and Rust.",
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
    // While rust-mapping.json's `ladder` says the crate has none of the module (`kind: "none"`).
    lacks: {
      rust: "The commutative ladders are in the npm and Python packages only: the crate has no ladder module.",
    },
    sections: [
      {
        title: "Loading",
        text: {
          typescript:
            "A WebAssembly module of its own (`@topolab/tda/ladder.wasm`), loaded apart from the root's.",
        },
        lacks: {
          python: "The Python package loads its compiled module on import, so it has no {names}.",
          rust: "The crate is linked into the program and its version is the one Cargo resolves, so it has no {names}.",
        },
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
      {
        title: "Types",
        types: true,
        lacks: {
          typescript:
            "The npm package types a summand inline, as `CLnIndecomposable & { multiplicity: number }`, so it has no {names}.",
          python:
            "The Python package loads its compiled module on import and gives the connected persistence diagram's record as a dict, so it has no {names}.",
          rust: "The crate's ladder items take and return their own types, given with each item, so it has no {names}.",
        },
      },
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
        text: {
          typescript:
            "Experimental: may change or go away in any release. Each handle holds native memory until `dispose()` or `unload()`.",
          python:
            "Experimental: may change or go away in any release. Each handle holds native memory until its `with` block ends, `dispose()` is called, or it is collected.",
        },
        names: ["prepareComplex", "augmentedArrangement"],
      },
      {
        title: "Types",
        types: true,
        lacks: { rust: "In Rust a complex is a value the program holds, so the crate has no {names}." },
      },
    ],
  },
  {
    slug: "types",
    module: "@topolab/tda",
    title: "Types",
    description:
      "The inputs and results of topolab TDA: complexes, diagrams, representatives, vineyards, presentations, as TypeScript interfaces, Python classes and Rust structs.",
    sections: [
      {
        title: "Types",
        text: {
          typescript:
            "The results are plain objects of typed arrays, numbers, strings and booleans. A function's options object is documented with the function.",
          python: "The results are frozen dataclasses of NumPy arrays, numbers and strings.",
        },
        lacks: {
          python:
            "The Python package takes NumPy arrays and mappings as input, raises `MemoryError` where the npm package throws a `CapacityError`, and loads its compiled module on import, so it has no {names}.",
          rust: "The crate's items take and return their own types, given with each item; the other types of this page have no counterpart in the crate.",
        },
        types: true,
      },
    ],
  },
];

/** The modules of each entry point, in the three languages. */
const MODULES = {
  "@topolab/tda": { python: "topolab_tda", rust: "topolab_tda" },
  "@topolab/tda/ladder": { python: "topolab_tda.ladder", rust: null },
  "@topolab/tda/experimental": { python: "topolab_tda.experimental", rust: "topolab_tda" },
};

/** Python errors and the npm errors of the same refusal (python/tests/test_oracle.py compares them). */
const ERRORS = {
  TypeError: "`TypeError`",
  ValueError: "`RangeError`",
  MemoryError: "`RangeError` with `code: 'TOO_LARGE'`",
  RuntimeError: "`Error`",
};

/** The languages, in the order of the language switch. */
export const LANGS = ["typescript", "python", "rust"];

/**
 * The entries whose computation topolab OT has too, run by the same Rust code (the crate's distances are a
 * verbatim copy of topolab OT's module `persistence`; scripts/sync-ot-diagram.mjs checks it): the name, which is
 * the anchor, of the OT entry in each language.
 */
const OT_API = "https://topolab.ai/ot/docs/api/";
const SHARED = {
  diagramWasserstein: {
    typescript: "diagramWasserstein",
    python: "diagram_wasserstein",
    rust: "persistence::wasserstein",
  },
  diagramBottleneck: {
    typescript: "diagramBottleneck",
    python: "diagram_bottleneck",
    rust: "persistence::bottleneck",
  },
};

const read = (file) => JSON.parse(fs.readFileSync(path.join(REFERENCE, file), "utf8"));

// ---------------------------------------------------------------------------
// Markup
// ---------------------------------------------------------------------------

const oneLine = (md) => md.replace(/\s*\n\s*/g, " ").trim();
const cell = (md) => oneLine(md).replace(/\|/g, "\\|");
const code = (s) => (s.includes("`") ? `\`\` ${s} \`\`` : `\`${s}\``);
/** `<` outside code spans as an entity, so that Markdown in an HTML block does not read it as a tag. */
const escapeText = (md) =>
  md
    .split(/(`+[^`]*`+)/)
    .map((part, i) => (i % 2 ? part : part.replace(/</g, "&lt;")))
    .join("");

/** A block of Markdown shown for the languages listed (src/styles/language.css). */
const block = (langs, md) =>
  [`<div class="lang-text" data-lang="${langs.join(" ")}">`, "", md, "", "</div>"].join("\n");

/** "`a`", "`a` or `b`", "`a`, `b` or `c`". */
function list(names, word = "or") {
  const c = names.map(code);
  return c.length < 2 ? (c[0] ?? "") : `${c.slice(0, -1).join(", ")} ${word} ${c.at(-1)}`;
}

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
export { firstSentence };

// ---------------------------------------------------------------------------
// The model: every entry, its page, and its anchor in each language
// ---------------------------------------------------------------------------

/** The Rust items an entry's mapping names, in order, each once. */
const itemsOf = (text) => [...new Set([...text.matchAll(/\[\[([\w:]+)\]\]/g)].map((m) => m[1]))];

export function model() {
  const ts = tsModel(PACKAGE_SRC);
  const python = read("python.json");
  const rust = read("rust-mapping.json");
  const pages = [];
  /** `entry point name` (the npm name, or the Python name of a Python-only entry) → { page, ids }. */
  const where = new Map();

  for (const spec of PAGES) {
    const page = { ...spec, lacks: { ...spec.lacks } };
    if (page.lacks.rust && !moduleLacksRust(rust, page.module)) delete page.lacks.rust;
    const mod = ts.find((m) => m.specifier === page.module);
    const pyMod = python.modules.find((m) => m.module === MODULES[page.module].python);
    const jsByName = new Map(mod.exports.map((e) => [e.name, e]));
    const pyByName = new Map(pyMod.entries.map((e) => [e.name, e]));
    const options = new Set(
      mod.exports.filter((e) => e.kind === "function" && e.options).map((e) => e.options.type),
    );
    /** Rust heading → the entry that has it on this page (a second entry with it is merged into the first). */
    const rustHeadings = new Map();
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
        const mapping = e.kind === "function" ? rustOf(rust, page.module, e.id) : rust.types[e.id];
        e.rust = page.lacks?.rust ? undefined : mapping;
        // The Rust heading: a function's first item, or the last one of a computation in steps (the one that
        // computes the result); a type's item.
        if (e.rust && (e.kind === "type" || e.rust.kind !== "none")) {
          const items = itemsOf(e.kind === "type" ? e.rust : e.rust.text);
          e.rustItems = items;
          e.rustHeading = e.kind === "function" && e.rust.kind === "steps" ? items.at(-1) : items[0];
          const first = rustHeadings.get(e.rustHeading);
          if (first) {
            first.merged.push(e);
            e.mergedInto = first;
          } else {
            rustHeadings.set(e.rustHeading, e);
            e.merged = [];
          }
        }
        e.ids = {
          typescript: e.js?.name,
          python: e.py?.name,
          rust: e.rustHeading && !e.mergedInto ? e.rustHeading : undefined,
        };
        const key = `${page.module} ${e.id}`;
        if (where.has(key)) throw new Error(`${key} is on two pages`);
        where.set(key, { page: page.slug, id: e.id, ids: e.ids, entry: e });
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
  // The anchor of each section, as Starlight makes it from the title.
  for (const page of pages) {
    const slugger = new GithubSlugger();
    for (const section of page.sections) section.slug = slugger.slug(section.title);
  }
  return { ts, python, rust, pages, where };
}

/**
 * The Rust mapping of a function: rust-mapping.json's entry of its npm name. For @topolab/tda/ladder, `ladder` is
 * either one mapping for the whole module (`{ kind: "none", text }`: the crate has none of it) or an object of
 * the module's functions' mappings by npm name (`ladder.ripsThinningLadder`).
 */
function rustOf(rust, module, name) {
  const table = module === "@topolab/tda/ladder" ? rust.ladder : rust;
  if (table?.kind) return table;
  const r = table?.[name];
  if (!r)
    throw new Error(
      `rust-mapping.json has no entry for ${module === "@topolab/tda" ? "" : "ladder."}${name}`,
    );
  return r;
}

/** Whether rust-mapping.json maps none of a module: one `kind: "none"` mapping for the whole of it. */
const moduleLacksRust = (rust, module) => module === "@topolab/tda/ladder" && rust.ladder?.kind === "none";

/** Whether an entry is shown in a language: it exists there and is not merged into another entry. */
const has = (e, lang) => Boolean(e.ids[lang]);

// ---------------------------------------------------------------------------
// Rendering
// ---------------------------------------------------------------------------

const NUMPY = {
  Float64Array: "float64 array",
  Float32Array: "float32 array",
  Uint32Array: "uint32 array",
  Int32Array: "int32 array",
  Uint8Array: "uint8 array",
  Uint16Array: "uint16 array",
};

function renderer({ rust, where }) {
  /** The entry of a name (in its npm spelling) of a module, or of the root module. */
  const at = (module, name) => where.get(`${module} ${name}`) ?? where.get(`@topolab/tda ${name}`);
  /** The URL of an entry in a language, or undefined when the language does not show it. */
  const url = (to, lang) => (to.ids[lang] ? `/api/${to.page}/#${to.ids[lang]}` : undefined);

  /** `[[X]]` (an npm doc comment's {@link X}) as a link to X's TypeScript entry, or as code. */
  const links = (md, module) =>
    md.replace(/\[\[([\w.]+)\]\]/g, (_, name) => {
      const to = at(module, name.split(".")[0]);
      const href = to && url(to, "typescript");
      return href ? `[${code(name)}](${href})` : code(name);
    });
  /** `[[rips::rips_from_points]]` as a link to its page on docs.rs. */
  const rustLinks = (md) =>
    md.replace(/\[\[([\w:]+)\]\]/g, (_, item) => {
      const doc = rust.docs[item];
      if (!doc) throw new Error(`rust-mapping.json: no docs path for ${item}`);
      return `[${code(item)}](${DOCS_RS}${doc})`;
    });
  /** A type as code, each type name that `href` links set apart as a link; the rest in code spans between. */
  const linkedType = (type, href) => {
    const out = [];
    let run = "";
    const flush = () => {
      const m = /^(\s*)(.*?)(\s*)$/s.exec(run);
      if (m[2]) out.push(`${m[1]}${code(m[2])}${m[3]}`);
      else out.push(run);
      run = "";
    };
    for (const part of type.split(/(\b[A-Z]\w*\b)/).filter(Boolean)) {
      const to = /^[A-Z]\w*$/.test(part) && href(part);
      if (to) {
        flush();
        out.push(`[${code(part)}](${to})`);
      } else run += part;
    }
    flush();
    return out.join("");
  };
  /** An npm type as code, each type name of the package linked to its TypeScript entry. */
  const typeLinks = (type, module) =>
    linkedType(type, (name) => {
      const to = at(module, name);
      return to && url(to, "typescript");
    });
  /** A Python type annotation as code, each class of the package linked to its Python entry. */
  const pyTypeLinks = (type, module) =>
    linkedType(type, (name) => {
      const to = at(module, name);
      return to && to.entry.kind === "type" && url(to, "python");
    });
  /** Python text in TypeScript: the function's parameter names and the literals in their npm spelling. */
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
  /** npm text in Python: names in snake_case, literals and typed arrays in Python's spelling, links to Python entries. */
  const toPy = (md, module) =>
    md
      .replace(/\[\[([\w.]+)\]\]/g, (_, name) => {
        const [head, ...rest] = name.split(".");
        const to = at(module, head);
        const py = [to?.entry.kind === "function" ? snake(head) : head, ...rest.map(snake)].join(".");
        const href = to && url(to, "python");
        return href ? `[${code(py)}](${href})` : code(py);
      })
      .replace(
        /`(Float64Array|Float32Array|Uint32Array|Int32Array|Uint8Array|Uint16Array)`/g,
        (_, t) => NUMPY[t],
      )
      .replace(/`([^`]+)`/g, (whole, inner) => {
        const out = inner
          .replace(/\b[a-z][a-z0-9]*[A-Z][A-Za-z0-9]*\b/g, (w) => snake(w))
          .replace(/'([a-z]+[A-Z][A-Za-z]*)'/g, (_, w) => `'${snake(w)}'`)
          .replace(/\bInfinity\b/g, "inf")
          .replace(/\bundefined\b/g, "None")
          .replace(/\bnull\b/g, "None")
          .replace(/\btrue\b/g, "True")
          .replace(/\bfalse\b/g, "False");
        return `\`${out}\``;
      });
  return { at, url, links, rustLinks, typeLinks, pyTypeLinks, toJs, toPy };
}

/** The citations of a text, as the References line. */
function references(...texts) {
  const cites = [...new Set([...texts.join(" ").matchAll(/\[@([\w-]+)/g)].map((m) => m[1]))];
  return cites.length ? `**References** ${cites.map((c) => `[@${c}]`).join(", ")}` : "";
}

/** The sentence that names the same function of topolab OT, in a language. */
function shared(e, lang) {
  const name = SHARED[e.id]?.[lang];
  if (!name) return "";
  const link = `[${code(name)}](${OT_API}?lang=${lang}#${name})`;
  return lang === "rust"
    ? `The crate \`topolab-ot\` has the same function, the same code: ${link}.`
    : `topolab OT has the same function, run by the same Rust code: ${link}.`;
}

// --- TypeScript -------------------------------------------------------------

function tsFunction(e, r) {
  const out = [`### ${e.js.name} {#${e.ids.typescript}}`, "", "```ts", e.js.signature, "```", ""];
  out.push(r.links(e.js.doc, e.module), "");
  const same = shared(e, "typescript");
  if (same) out.push(same, "");
  const rows = pairParameters(e.js, e.py).filter((row) => row.js);
  if (rows.length) {
    const opts = e.js.options?.param ?? "opts";
    out.push("| Parameter | Meaning | Default |", "|---|---|---|");
    for (const row of rows) {
      const name = row.kind === "option" ? `${opts}.${row.js.name}` : row.js.name;
      const stated = row.kind === "option" ? tsDefault(row.js.doc) : undefined;
      const doc = row.kind === "option" ? r.links(row.js.doc, e.module) : "";
      // A last sentence that only says the default, or that the option is required, is the Default column's.
      const own =
        stated !== undefined
          ? doc.replace(/\s*Default (`[^`]+`|[^\s.]+(?:\.\d+)?)\.$/, "")
          : !row.js.optional
            ? doc.replace(/\s*Required\.$/, "")
            : doc;
      const meaning = row.kind === "option" ? own || code(row.js.type) : r.typeLinks(row.js.type, e.module);
      const def = !row.js.optional
        ? "required"
        : stated !== undefined
          ? code(pyToJsValue(stated, camel))
          : row.py && row.py.default !== null
            ? code(pyToJsValue(row.py.default, camel))
            : "optional";
      out.push(`| ${code(name)} | ${cell(meaning)} | ${def} |`);
    }
    out.push("");
  }
  out.push(`**Returns** ${r.typeLinks(e.js.returns, e.module)}`, "");
  // Errors: the docstring's Raises, each with the npm class of the same refusal and the npm names.
  if (e.py?.doc.raises.length) {
    const names = new Map(
      pairParameters(e.js, e.py)
        .filter((x) => x.js && x.py)
        .map((x) => [x.py.name, x.js.name]),
    );
    out.push("**Errors**", "");
    for (const err of e.py.doc.raises)
      out.push(`- ${ERRORS[err.type] ?? code(err.type)}: ${oneLine(r.toJs(err.text, names))}`);
    out.push("");
  }
  const refs = references(e.js.doc, e.py ? JSON.stringify(e.py.doc) : "");
  if (refs) out.push(refs, "");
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

function tsType(e, r) {
  const out = [`### ${e.js.name} {#${e.ids.typescript}}`, "", "```ts", tsDeclaration(e.js), "```", ""];
  out.push(r.links(e.js.doc, e.module), "");
  if (e.js.properties?.length) {
    out.push("| Field | Meaning |", "|---|---|");
    for (const p of e.js.properties)
      out.push(
        `| ${code(p.name + (p.method ? "()" : ""))} | ${cell(r.links(p.doc, e.module) || r.typeLinks(p.type, e.module))} |`,
      );
    out.push("");
  }
  return out.join("\n");
}

// --- Python -----------------------------------------------------------------

function pyFunction(e, r) {
  const doc = e.py.doc;
  const out = [`### ${e.py.name} {#${e.ids.python}}`, "", "```py", e.py.signature, "```", ""];
  out.push(doc.text, "");
  const same = shared(e, "python");
  if (same) out.push(same, "");
  if (e.py.params.length) {
    out.push("| Parameter | Meaning | Default |", "|---|---|---|");
    for (const p of e.py.params)
      out.push(
        `| ${code(p.name)} | ${cell(doc.parameters[p.name] ?? (p.annotation ? code(p.annotation) : ""))} | ${p.default === null ? "required" : code(p.default)} |`,
      );
    out.push("");
  }
  const ret = doc.returns[0];
  const annotation = /->\s*(.+)$/s.exec(e.py.signature)?.[1]?.trim();
  if (ret || annotation)
    out.push(
      `**Returns** ${r.pyTypeLinks(ret?.type ?? annotation, e.module)}${ret?.text ? `: ${oneLine(ret.text)}` : ""}`,
      "",
    );
  if (doc.raises.length) {
    out.push("**Errors**", "");
    for (const err of doc.raises) out.push(`- ${code(err.type)}: ${oneLine(err.text)}`);
    out.push("");
  }
  const refs = references(JSON.stringify(doc));
  if (refs) out.push(refs, "");
  return out.join("\n");
}

function pyType(e, r) {
  const out = [`### ${e.py.name} {#${e.ids.python}}`, "", "```py", e.py.signature, "```", ""];
  out.push(e.py.doc.text, "");
  const jsProps = new Map((e.js?.properties ?? []).map((p) => [snake(p.name), p]));
  const fields = e.py.fields ?? [];
  const members = (e.py.members ?? []).filter((m) => m.kind !== "with");
  if (fields.length || members.length) {
    out.push("| Field | Meaning |", "|---|---|");
    // A field the docstring does not describe is described by the npm field of the same name, in Python's terms.
    const meaning = (name, own) => {
      const js = jsProps.get(name);
      return own || (js ? r.toPy(js.doc || js.type, e.module) : "");
    };
    for (const f of fields) out.push(`| ${code(f.name)} | ${cell(meaning(f.name, f.text ?? ""))} |`);
    for (const m of members) {
      const name = m.kind === "method" ? m.signature : m.name;
      out.push(`| ${code(name)} | ${cell(meaning(m.name, m.text ?? m.doc?.text ?? ""))} |`);
    }
    out.push("");
  }
  const block = (e.py.members ?? []).find((m) => m.kind === "with");
  if (block) out.push(`A \`with\` block: ${oneLine(block.text)}`, "");
  return out.join("\n");
}

// --- Rust -------------------------------------------------------------------

/**
 * The Rust view of an entry: each item the mapping names, in its order, with its declaration, its summary and
 * its page on docs.rs; an options struct's fields once; the errors of each item that documents them, and the
 * error types of the others.
 */
function rustEntry(e, r) {
  const head = e.rustHeading;
  const out = [`### ${head} {#${e.ids.rust}}`, ""];
  const items = e.rustItems;
  const text = e.kind === "type" ? e.rust : e.rust.text;
  // How the items compute the entry, when it is more than the one item.
  if (e.kind === "function" && (e.rust.kind === "steps" || text !== `[[${head}]]`))
    out.push(`${e.rust.kind === "steps" ? "In steps: " : ""}${r.rustText(text)}.`, "");
  const options = new Set();
  const errorTypes = new Map();
  items.forEach((path, i) => {
    const item = rustItem(path);
    const link = `[${code(path)}](${DOCS_RS}${r.rustDocs(path)})`;
    // The heading names the item it starts with; another item is named by its link.
    if (i > 0 || path !== head) out.push(`#### ${link}`, "");
    out.push("```rust", item.decl, "```", "");
    if (item.summary)
      out.push(`${escapeText(item.summary)}${i === 0 && path === head ? ` ${link} on docs.rs.` : ""}`, "");
    const o = item.options;
    if (o && !options.has(o.type)) {
      options.add(o.type);
      out.push(
        `The fields of ${code(o.arg)}, a ${code(o.type)}:`,
        "",
        "| Field | Meaning | Default |",
        "|---|---|---|",
      );
      for (const f of o.fields)
        out.push(
          `| ${code(`${f.name}: ${f.type}`)} | ${cell(escapeText(f.doc))} | ${o.defaults?.[f.name] ? code(o.defaults[f.name]) : "required"} |`,
        );
      out.push("");
    }
    if (item.fields?.some((f) => f.doc)) {
      out.push("| Field | Meaning |", "|---|---|");
      for (const f of item.fields)
        out.push(`| ${code(`${f.name}: ${f.type}`)} | ${cell(escapeText(f.doc))} |`);
      out.push("");
    }
    if (item.errors) out.push(`**Errors** ${escapeText(item.errors)}`, "");
    else if (item.error) errorTypes.set(item.error.path, item.error.page);
  });
  const same = shared(e, "rust");
  if (same) out.push(same, "");
  if (errorTypes.size)
    out.push(
      `**Errors** An \`Err\` of ${[...errorTypes]
        .map(([p, page]) => `[${code(p === "Error" ? "topolab_tda::Error" : p)}](${DOCS_RS}${page})`)
        .join(" or ")}.`,
      "",
    );
  return out.join("\n");
}

// --- Pages ------------------------------------------------------------------

/** One entry: the view of each language that has it. */
function renderEntry(e, r) {
  const views = [];
  if (has(e, "typescript"))
    views.push(["typescript", e.kind === "function" ? tsFunction(e, r) : tsType(e, r)]);
  if (has(e, "python")) views.push(["python", e.kind === "function" ? pyFunction(e, r) : pyType(e, r)]);
  if (has(e, "rust")) views.push(["rust", rustEntry(e, r)]);
  // A heading of the same name (and anchor) in two languages is written once, for both.
  const out = ['<div class="ref-entry">', ""];
  const headings = views.map(([, md]) => md.split("\n")[0]);
  const done = new Set();
  views.forEach(([lang, md], i) => {
    const same = views.filter((_, j) => headings[j] === headings[i]).map(([l]) => l);
    let body = md;
    if (same.length > 1) {
      body = md.split("\n").slice(1).join("\n");
      if (!done.has(headings[i])) out.push(block(same, headings[i]), "");
      done.add(headings[i]);
    }
    out.push(block([lang], body.trim()), "");
  });
  out.push("</div>");
  return out.join("\n");
}

/** The npm names of the entries of a section that a language lacks (those merged into another apart). */
function lacking(section, lang, page) {
  if (page.lacks?.[lang]) return [];
  return section.entries.filter((e) => !has(e, lang) && !e.mergedInto).map((e) => e.id);
}

function renderPage(page, r) {
  const out = ["---", `title: ${page.title}`, `description: ${JSON.stringify(page.description)}`, "---", ""];
  out.push(
    `<!-- Generated by scripts/gen-reference.mjs from the npm package's declarations, the Python package's docstrings (src/tda-docs/reference/python.json), src/tda-docs/reference/rust-mapping.json and the crate's source. Do not edit: run \`npm run reference\`. -->`,
    "",
  );
  const mods = MODULES[page.module];
  out.push(block(["typescript"], `From ${code(page.module)}.`), "");
  out.push(block(["python"], `From ${code(mods.python)}.`), "");
  out.push(
    block(
      ["rust"],
      page.lacks?.rust ?? `From the crate ${code("topolab_tda")}, [on docs.rs](https://docs.rs/topolab-tda).`,
    ),
    "",
  );
  for (const section of page.sections) {
    const parts = { typescript: [], python: [], rust: [] };
    const text =
      typeof section.text === "string"
        ? {
            typescript: section.text,
            python: section.text.replace(/`([a-z][a-z0-9]*[A-Z][A-Za-z0-9]*)`/g, (_, n) => code(snake(n))),
          }
        : (section.text ?? {});
    for (const lang of LANGS) {
      if (page.lacks?.[lang]) continue;
      if (text[lang]) parts[lang].push(text[lang]);
      const names = lacking(section, lang, page);
      if (names.length) {
        const template = section.lacks?.[lang];
        if (template) parts[lang].push(template.replace("{names}", list(names)));
        else if (lang === "rust" && section.entries.every((e) => has(e, "rust") || e.rust?.text))
          // The mapping's reason for each function the crate lacks, the functions of one reason together.
          for (const [why, group] of Map.groupBy(
            section.entries.filter((e) => !has(e, "rust") && !e.mergedInto),
            (e) => e.rust.text,
          ))
            parts.rust.push(
              `${list(
                group.map((e) => e.id),
                "and",
              )}: ${r.rustLinks(why).replace(/^[A-Z](?=[a-z ])/, (c) => c.toLowerCase())}`,
            );
        else
          throw new Error(
            `${page.slug} / ${section.title}: ${lang} has no ${names.join(", ")}; say why in the section's lacks.${lang}`,
          );
      }
      // Entries that one Rust item serves together.
      if (lang === "rust")
        for (const e of section.entries.filter((x) => x.merged?.length))
          parts.rust.push(
            `In the crate, [${code(e.rustHeading)}](#${e.ids.rust}) is the item for both ${list([e.id, ...e.merged.map((m) => m.id)], "and")}.`,
          );
    }
    const shown = LANGS.filter((lang) => parts[lang].length || section.entries.some((e) => has(e, lang)));
    if (!shown.length) continue;
    out.push(shown.length === LANGS.length ? `## ${section.title}` : block(shown, `## ${section.title}`), "");
    // The text of each language, written once when two languages have the same.
    for (const lang of LANGS) {
      if (!parts[lang].length) continue;
      const md = parts[lang].join("\n\n");
      const same = LANGS.filter((l) => parts[l].length && parts[l].join("\n\n") === md);
      if (same[0] !== lang) continue;
      out.push(block(same, md), "");
    }
    for (const e of section.entries) if (LANGS.some((l) => has(e, l))) out.push(renderEntry(e, r), "");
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
    'description: "Every function and type of topolab TDA for WebAssembly (@topolab/tda), Python (topolab_tda) and Rust (topolab_tda), each written in the language you choose."',
    "---",
    "",
    "<!-- Generated by scripts/gen-reference.mjs. Do not edit: run `npm run reference`. -->",
    "",
    "Use the selector at the top of the page to choose a package. WebAssembly shows the npm package’s JavaScript and TypeScript API. An entry gives, in that language, the name, the signature, the parameters, the result, the errors and the package's own text: the npm package's documentation comment in TypeScript, the Python package's docstring in Python, and in Rust the summary of each crate item, linked to its page on docs.rs. What a language does not have is said once, at the top of its section.",
    "",
    "## Names",
    "",
    "| | TypeScript | Python | Rust |",
    "|---|---|---|---|",
    "| Package | `@topolab/tda` (npm) | `topolab-tda` (PyPI), imported as `topolab_tda` | `topolab-tda` (crates.io), `topolab_tda` |",
    "| Entry points | `@topolab/tda`, `@topolab/tda/ladder`, `@topolab/tda/experimental` | `topolab_tda`, `topolab_tda.ladder`, `topolab_tda.experimental` | the crate's modules, [on docs.rs](https://docs.rs/topolab-tda) |",
    "| Functions | camelCase: `ripsPersistence` | snake_case: `rips_persistence` | per module: `rips::rips_from_points` |",
    "| Options | an object: `{ maxDim: 1 }` | keyword-only arguments: `max_dim=1` | a struct or arguments: `RipsOptions { max_dim: 1, .. }` |",
    "| Scales | `'edgeLength'`, `'squaredRadius'`, … | `'edge_length'`, `'squared_radius'`, … | the values themselves |",
    "",
    "## Errors",
    "",
    "| Refusal | TypeScript | Python | Rust |",
    "|---|---|---|---|",
    "| a value of the wrong type, an unknown option | `TypeError` | `TypeError` | does not compile |",
    "| a value out of range, input the engine refuses (`invalid input: …`), an input over a size limit (`input too large: …`) | `RangeError` | `ValueError` | `Err(Error::InvalidInput)`, `Err(Error::TooLarge)` |",
    "| a request too large to allocate, told before allocating | `RangeError` with `code: 'TOO_LARGE'` | `MemoryError` | `Err(Error::TooLarge)` |",
    "| any other failure inside an engine | `Error` | `RuntimeError` | an error type of the item |",
    "",
    "The messages are the same in TypeScript and Python, with the parameter names of each language; [Getting started](/getting-started/#errors) gives the details per language.",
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
    "| TypeScript | Python | Rust |",
    "|---|---|---|",
  );
  for (const page of m.pages) {
    for (const section of page.sections) {
      for (const e of section.entries) {
        if (e.kind !== "function") continue;
        const mapping = rustOf(m.rust, page.module, e.id);
        const js = `[${code(e.js.name)}](/api/${page.slug}/#${e.ids.typescript})${page.module === "@topolab/tda" ? "" : ` (${code(page.module.replace("@topolab/tda", ""))})`}`;
        const py = e.py
          ? `[${code(page.module === "@topolab/tda" ? e.py.name : `${MODULES[page.module].python.replace("topolab_tda.", "")}.${e.py.name}`)}](/api/${page.slug}/?lang=python#${e.ids.python})`
          : "none";
        const rs =
          mapping.kind === "none"
            ? // The entry says why; the table names only another crate that has it.
              /topolab-ot/.test(mapping.text)
              ? "none: the crate [`topolab-ot`](https://crates.io/crates/topolab-ot)"
              : "none"
            : `${mapping.kind === "steps" ? "in steps: " : ""}${r.rustLinks(mapping.text)}`;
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

/**
 * Where each entry is in each language: its anchor when the language shows it; otherwise the anchor of its
 * section, which says why the language lacks it (or the page, when the page says so).
 */
function anchors(m) {
  const out = {};
  for (const page of m.pages)
    for (const section of page.sections)
      for (const e of section.entries) {
        const urls = {};
        for (const lang of LANGS) {
          const id = e.ids[lang] ?? (e.mergedInto ? e.mergedInto.ids[lang] : undefined);
          const query = lang === "typescript" ? "" : `?lang=${lang}`;
          urls[lang] = `/api/${page.slug}/${query}#${id ?? (page.lacks?.[lang] ? "_top" : section.slug)}`;
        }
        out[`${page.module} ${e.id}`] = urls;
      }
  return Object.fromEntries(Object.entries(out).sort(([a], [b]) => a.localeCompare(b)));
}

/** Every file the generator writes, relative to the site: { path: content }. */
export function generate() {
  const m = model();
  const r = renderer(m);
  r.rustDocs = (item) => {
    const doc = m.rust.docs[item];
    if (!doc) throw new Error(`rust-mapping.json: no docs path for ${item}`);
    return doc;
  };
  /** A mapping's text: each item as code (the entry gives each below), `persistence` linked to its Rust entry. */
  r.rustText = (text) =>
    text
      .replace(/\[\[([\w:]+)\]\]/g, (_, item) => code(item))
      .replace(/`persistence`/g, () => {
        const to = m.where.get("@topolab/tda persistence");
        return `[${code(to.ids.rust)}](/api/${to.page}/#${to.ids.rust})`;
      });
  const files = {};
  files["src/content/docs/api/index.md"] = renderIndex(m, r);
  for (const page of m.pages) files[`src/content/docs/api/${page.slug}.md`] = renderPage(page, r);
  files["src/tda-docs/reference/redirects.json"] = JSON.stringify(redirects(m), null, 2) + "\n";
  files["src/tda-docs/reference/entries.json"] = JSON.stringify(anchors(m), null, 2) + "\n";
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
