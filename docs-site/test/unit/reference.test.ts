/**
 * The API reference (scripts/gen-reference.mjs): the committed pages are what the generator writes from the
 * npm package's declarations, python.json and rust-mapping.json; the npm and Python packages agree on which
 * functions and types exist, on every parameter's name (after case conversion) and on every default, but for
 * the differences listed here with their reasons; every npm function has its Rust mapping; the language notes
 * of the guides and the Changelog page are made as they should be.
 * Run by `npm run test:unit`.
 */
import fs from "node:fs";
import path from "node:path";
import { describe, test } from "node:test";
import assert from "node:assert/strict";
import { fileURLToPath } from "node:url";
import { generate, PACKAGE_SRC, PAGES } from "../../scripts/gen-reference.mjs";
import { tsModel } from "../../scripts/reference/ts-model.mjs";
import {
  disagreements,
  jsToPyValue,
  pairParameters,
  snake,
  tsDefault,
} from "../../scripts/reference/pair.mjs";
import { changelogPage } from "../../src/integrations/changelog.mjs";

const SITE = fileURLToPath(new URL("../../", import.meta.url));
const read = (rel: string) => fs.readFileSync(path.join(SITE, rel), "utf8");
const python = JSON.parse(read("src/tda-docs/reference/python.json"));
const rust = JSON.parse(read("src/tda-docs/reference/rust-mapping.json"));
const ts = tsModel(PACKAGE_SRC);

/**
 * The differences between the packages that are by design, each with its reason. A difference not listed
 * fails the test; a listed one that no longer exists fails it too, so the list stays exact.
 */
const ONLY = {
  npm: {
    "@topolab/tda load": "Python imports its compiled module with the package",
    "@topolab/tda unload": "Python imports its compiled module with the package",
    "@topolab/tda isLoaded": "Python imports its compiled module with the package",
    "@topolab/tda/ladder load": "Python imports its compiled module with the package",
    "@topolab/tda/ladder unload": "Python imports its compiled module with the package",
    "@topolab/tda/ladder isLoaded": "Python imports its compiled module with the package",
    "@topolab/tda LoadSource": "the argument of load",
    "@topolab/tda/ladder LoadSource": "the argument of load",
    "@topolab/tda Vec": "a JavaScript array or typed array; Python takes anything NumPy reads",
    "@topolab/tda ComplexLike": "a complex as a JavaScript object; Python takes a Complex or a mapping",
    "@topolab/tda Grid": "an image as { values, shape }; Python takes a NumPy array",
    "@topolab/tda EllipsoidAxes": "an option's value type; Python takes the same values",
    "@topolab/tda CapacityError": "Python raises MemoryError",
    "@topolab/tda CapacityDetails": "the details of CapacityError",
    "@topolab/tda/ladder CpdPointV1": "a JSON record type; Python returns the record as a dict",
    "@topolab/tda/ladder CpdCouplingV1": "a JSON record type; Python returns the record as a dict",
    "@topolab/tda/ladder CpdRecordV1": "a JSON record type; Python returns the record as a dict",
    "@topolab/tda/ladder CpdRecordMeta": "a JSON record type; Python takes the meta as a mapping",
  } as Record<string, string>,
  python: {
    "topolab_tda.ladder.Summand":
      "a summand of a CL(4) decomposition; npm writes it as an object literal type",
  } as Record<string, string>,
  defaults: {
    "@topolab/tda ellipsoidRipsComplex.maxEdgeLength": "no cutoff: Infinity in npm, None in Python",
    "@topolab/tda ellipsoidRipsPersistence.maxEdgeLength": "no cutoff: Infinity in npm, None in Python",
    "@topolab/tda ellipsoidCechComplex.maxRadius": "no cutoff: Infinity in npm, None in Python",
    "@topolab/tda ellipsoidCechPersistence.maxRadius": "no cutoff: Infinity in npm, None in Python",
    "@topolab/tda coarsenPresentation.ybins": "npm documents it as xbins (default 0), Python's default is 0",
    "@topolab/tda rivetPresentation.degree":
      "the vendored npm 0.4.0 defaults to 0; the next release, as Python's None, takes the file's --homology, else 0",
  } as Record<string, string>,
  names: {
    "@topolab/tda/ladder ripsThinningLadder(cloud)":
      "npm's parameter is named cloud, Python's points (positional)",
  } as Record<string, string>,
};

describe("the API reference", () => {
  test("the committed pages, redirects and entries are what the generator writes", () => {
    const files = generate();
    for (const [rel, text] of Object.entries(files))
      assert.equal(read(rel), text, `${rel} is stale: npm run reference`);
    const pages = fs
      .readdirSync(path.join(SITE, "src/content/docs/api"))
      .map((f) => `src/content/docs/api/${f}`);
    assert.deepEqual(
      pages.sort(),
      Object.keys(files)
        .filter((f) => f.startsWith("src/content/docs/api/"))
        .sort(),
    );
  });

  test("each entry is written in each language on its own: one heading, no other language's names", () => {
    for (const [rel, text] of Object.entries(generate())) {
      if (!rel.startsWith("src/content/docs/api/") || rel.endsWith("index.md")) continue;
      for (const old of ["(Python:", "Not in the", "lang-panel", "lang-js", '<span class="lang-'])
        assert.ok(!text.includes(old), `${rel}: ${old}`);
      const ids = [...text.matchAll(/^#{2,4} .* \{#([^}]+)\}$/gm)].map((m) => m[1]);
      assert.equal(new Set(ids).size, ids.length, `${rel}: an anchor twice`);
      for (const entry of text.split('<div class="ref-entry">').slice(1)) {
        const body = entry.slice(0, entry.indexOf("\n</div>\n\n</div>") + 1 || undefined);
        const blocks = [
          ...body.matchAll(/<div class="lang-text" data-lang="([a-z ]+)">\n\n([\s\S]*?)\n\n<\/div>/g),
        ];
        for (const lang of ["typescript", "python", "rust"]) {
          const mine = blocks.filter((b) => b[1]!.split(" ").includes(lang)).map((b) => b[2]!);
          const headings = mine.join("\n").match(/^### /gm) ?? [];
          assert.ok(headings.length <= 1, `${rel}: an entry with ${headings.length} ${lang} headings`);
          if (mine.length) assert.equal(headings.length, 1, `${rel}: an entry without its ${lang} heading`);
        }
      }
    }
  });

  test("the npm and Python packages agree, but for the differences listed with their reasons", () => {
    assert.deepEqual(disagreements(ts, python, ONLY), []);
    // Every listed difference is still one.
    const none = { npm: {}, python: {}, defaults: {}, names: {} };
    const all = disagreements(ts, python, none).join("\n");
    for (const key of Object.keys(ONLY.npm)) assert.match(all, new RegExp(`^${key}: no `, "m"), key);
    for (const key of Object.keys(ONLY.python))
      assert.match(all, new RegExp(`^${key.replace(/\./g, "\\.")}: not in`, "m"), key);
    for (const key of Object.keys(ONLY.defaults)) {
      const [mod, rest] = [key.slice(0, key.lastIndexOf(" ")), key.slice(key.lastIndexOf(" ") + 1)];
      const [fn, opt] = rest.split(".");
      assert.ok(all.includes(`${mod} ${fn}(${opt} /`), key);
    }
    for (const key of Object.keys(ONLY.names)) assert.ok(all.includes(key.replace(/\)$/, " /")), key);
  });

  test("a parameter that disagrees is reported", () => {
    const js = {
      kind: "function",
      name: "f",
      params: [{ name: "points", optional: false }],
      options: {
        properties: [
          { name: "maxDim", optional: true, doc: "The top dimension. Default 1." },
          { name: "coeff", optional: true, doc: "The prime. Default 2." },
          { name: "onlyNpm", optional: true, doc: "" },
        ],
      },
    };
    const py = {
      name: "f",
      kind: "function",
      params: [
        { name: "cloud", kind: "positional", default: null },
        { name: "max_dim", kind: "keyword", default: "2" },
        { name: "coeff", kind: "keyword", default: "2" },
        { name: "only_python", kind: "keyword", default: "None" },
      ],
    };
    const out = disagreements(
      [{ specifier: "@x", python: "x", exports: [js] }],
      { modules: [{ module: "x", entries: [py] }] },
      { npm: {}, python: {}, defaults: {}, names: {} },
    );
    assert.deepEqual(out, [
      "@x f(points / cloud): the names differ after case conversion",
      "@x f(maxDim / max_dim): default 1 in npm, 2 in Python",
      "@x f(onlyNpm / —): an npm option the Python function does not have",
      "@x f(— / only_python): a Python parameter the npm function does not have",
    ]);
    assert.equal(pairParameters(js, py).length, 5);
  });

  test("names and defaults convert between the languages", () => {
    assert.equal(snake("ripsPersistence"), "rips_persistence");
    assert.equal(snake("decomposeCL4"), "decompose_cl4");
    assert.equal(snake("kFoldCoverComplex"), "k_fold_cover_complex");
    assert.equal(tsDefault("Keep these. Default `Infinity`: no cutoff."), "inf");
    assert.equal(tsDefault("`'T'` (default): each value"), "'T'");
    assert.equal(tsDefault("The order. Required: GUDHI defaults to 1."), undefined);
    assert.equal(jsToPyValue("'edgeLength'"), "'edge_length'");
    assert.equal(jsToPyValue("false"), "False");
  });

  test("every npm function has its Rust items, and every item its rustdoc path", () => {
    for (const mod of ts.filter((m) => m.specifier !== "@topolab/tda/ladder"))
      for (const e of mod.exports.filter((x: { kind: string }) => x.kind === "function"))
        assert.ok(rust[e.name], `rust-mapping.json has no entry for ${e.name}`);
    for (const item of JSON.stringify(rust).matchAll(/\[\[([\w:]+)\]\]/g))
      assert.ok(rust.docs[item[1]!], `rust-mapping.json: no docs path for ${item[1]}`);
  });

  test("every page of PAGES is in the sidebar", () => {
    const nav = read("src/tda-docs/nav.json");
    for (const page of PAGES) assert.ok(nav.includes(`"slug": "api/${page.slug}"`), page.slug);
  });

  test("the earlier URLs lead to the new pages", () => {
    const redirects = JSON.parse(read("src/tda-docs/reference/redirects.json"));
    assert.equal(redirects["/api/js/"], "/api/");
    assert.equal(redirects["/api/js/core/functions/ripspersistence/"], "/api/persistence/#ripsPersistence");
    assert.equal(
      redirects["/api/js/core/interfaces/ripspersistenceoptions/"],
      "/api/persistence/#ripsPersistence",
    );
    assert.equal(redirects["/python/getting-started/"], "/getting-started/?lang=python");
    assert.equal(redirects["/rust/getting-started/"], "/getting-started/?lang=rust");
    assert.equal(redirects["/python/api/"], "/api/?lang=python");
    for (const target of Object.values(redirects) as string[]) {
      const [page, id] = target.split("#");
      const slug = page!.replace(/\?.*$/, "").replace(/^\/|\/$/g, "") || "index";
      const file = ["md", "mdx"]
        .map((x) => path.join(SITE, "src/content/docs", `${slug === "api" ? "api/index" : slug}.${x}`))
        .find(fs.existsSync);
      assert.ok(file, `${target}: no page`);
      if (id) assert.ok(fs.readFileSync(file!, "utf8").includes(`{#${id}}`), `${target}: no entry ${id}`);
    }
  });
});

describe("the Changelog page", () => {
  test("is CHANGELOG.md under the page's front matter, with every release of the three packages", () => {
    const changelog = fs.readFileSync(path.join(SITE, "../CHANGELOG.md"), "utf8");
    const page = changelogPage(path.join(SITE, "../CHANGELOG.md"));
    assert.match(page, /^---\ntitle: Changelog\n/);
    assert.ok(page.includes(changelog.replace(/^# Changelog\n+/, "").trimEnd()));
    assert.doesNotMatch(page, /^# Changelog/m);
    for (const release of ["## [0.4.0]", "Python package `topolab-tda`", "Rust crate `topolab-tda`"])
      assert.ok(page.includes(release), release);
  });
});

describe("the language blocks of the guides", () => {
  type Jsx = {
    type: string;
    name: string;
    attributes: { type: string; name: string; value: string }[];
    children: unknown[];
  };
  const jsx = (name: string, attributes: Record<string, string>, children: unknown[]): Jsx => ({
    type: "mdxJsxFlowElement",
    name,
    attributes: Object.entries(attributes).map(([k, v]) => ({ type: "mdxJsxAttribute", name: k, value: v })),
    children,
  });

  test("label each panel, wrap the tabs, and link the Rust entries of the functions the TypeScript imports", async () => {
    const { remarkLanguageBlocks } = await import("../../src/plugins/remark-language-blocks.mjs");
    const code = "import { load, pointCloud, ripsPersistence } from '@topolab/tda';\n\nawait load();";
    const tabs = jsx("Tabs", { syncKey: "language" }, [
      jsx("TabItem", { label: "TypeScript" }, [{ type: "code", lang: "js", value: code }]),
      jsx("TabItem", { label: "Python" }, [{ type: "code", lang: "python", value: "import topolab_tda" }]),
    ]);
    const tree = { type: "root", children: [tabs] };
    remarkLanguageBlocks({ entries: path.join(SITE, "src/tda-docs/reference/entries.json") })()(tree);
    const block = tree.children[0] as Jsx;
    assert.equal(block.name, "div");
    assert.deepEqual(
      block.attributes.map((a) => [a.name, a.value]),
      [
        ["class", "lang-block"],
        ["data-langs", "typescript python"],
      ],
    );
    const [inner, note] = block.children as Jsx[];
    assert.equal(inner, tabs);
    for (const [i, lang] of ["typescript", "python"].entries())
      assert.equal(((inner!.children[i] as Jsx).children[0] as Jsx).attributes[1]!.value, lang);
    assert.equal(note!.attributes[1]!.value, "rust");
    const links = JSON.stringify(note).match(/"url":"[^"]+"/g);
    // pointCloud: the section that says why the crate has none; ripsPersistence: its Rust item.
    assert.deepEqual(links, [
      '"url":"/api/loading/?lang=rust#point-clouds-and-objects"',
      '"url":"/api/persistence/?lang=rust#rips::rips_from_points"',
    ]);
    assert.equal(block.children.length, 2, "no note for Python, which the block has");
  });
});

describe("the package READMEs", () => {
  test("link pages of the site, the merged pages in the package's language", () => {
    const DOCS = "https://topolab.ai/tda/docs/";
    for (const [readme, lang] of [
      ["../python/README.md", "python"],
      ["../rust/tda-core/README.md", "rust"],
      ["../README.npm.md", "typescript"],
    ] as const) {
      const links = [...read(readme).matchAll(/\]\((https:\/\/topolab\.ai\/tda\/docs\/[^)\s]*)\)/g)].map(
        (m) => m[1]!,
      );
      assert.ok(links.length >= 3, readme);
      for (const link of links) {
        const url = new URL(link);
        const rel = url.pathname.slice(new URL(DOCS).pathname.length).replace(/\/$/, "");
        const slug = rel === "" ? "index" : rel === "api" ? "api/index" : rel;
        const exists = ["md", "mdx"].some((x) =>
          fs.existsSync(path.join(SITE, "src/content/docs", `${slug}.${x}`)),
        );
        assert.ok(exists || rel === "changelog", `${readme}: ${link} is not a page`);
        if (url.searchParams.has("lang"))
          assert.equal(url.searchParams.get("lang"), lang, `${readme}: ${link}`);
      }
      if (lang !== "typescript") {
        assert.ok(
          links.includes(`${DOCS}getting-started/?lang=${lang}`),
          `${readme} links Getting started in its language`,
        );
        assert.ok(
          links.includes(`${DOCS}api/?lang=${lang}`),
          `${readme} links the API reference in its language`,
        );
      }
    }
  });
});
