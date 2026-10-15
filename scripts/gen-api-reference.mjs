#!/usr/bin/env node
/**
 * Generate the README "API Reference" from the package's entry points.
 *
 * Reads src/index.ts, src/ladder.ts, src/mapper/index.ts and
 * src/experimental.ts with the
 * TypeScript compiler API, takes every export of each entry point with its
 * JSDoc, and writes, per entry point, a table of every export (the list the
 * exports test pins) and, per function, its signature, its description and
 * its options (inherited ones included). The result is spliced into
 * README.md between the generated-section markers; re-running is idempotent.
 *
 *   node scripts/gen-api-reference.mjs          write README.md
 *   node scripts/gen-api-reference.mjs --check   exit 1 if README.md is stale
 */

import { readFileSync, writeFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import ts from 'typescript';

const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..');
const README = join(ROOT, 'README.md');
const HONESTY_FILE = join(ROOT, 'WASM_HONESTY.md');

export const BEGIN_MARKER = '<!-- BEGIN GENERATED API REFERENCE -->';
export const END_MARKER = '<!-- END GENERATED API REFERENCE -->';

/**
 * The entry points, and their functions grouped by capability, in the order
 * they are written. Every exported function must appear in exactly one group
 * and every exported type in the entry point's table; an unassigned function
 * is an error, so a new export forces a decision about where it belongs.
 */
export const ENTRY_POINTS = [
  {
    specifier: '@topolab/tda-wasm',
    source: 'src/index.ts',
    groups: [
      {
        title: 'Loading',
        blurb:
          'One module per thread: `load()` once, then plain calls. Every function that needs the module ' +
          'throws an `Error` until `load()` resolves; `pointCloud`, `materialize`, `flatten`, `insertOp` and ' +
          '`removeOp` are pure TypeScript and need none.',
        functions: ['load', 'unload', 'isLoaded', 'version']
      },
      {
        title: 'Point clouds and objects',
        functions: ['pointCloud', 'materialize', 'flatten']
      },
      {
        title: 'Complexes',
        blurb:
          'Each returns a filtered complex as typed arrays with the scale its values measure ' +
          '(`Complex`), simplices in the documented order: value, then dimension, then lexicographic on ' +
          'the increasing vertex lists, each simplex listing its vertices in increasing order. Read the ' +
          'scale before comparing values across builders.',
        functions: [
          'ripsComplex',
          'cechComplex',
          'delaunayCechComplex',
          'alphaComplex',
          'coupledAlphaComplex',
          'witnessComplex',
          'kFoldCoverComplex',
          'ellipsoidRipsComplex',
          'ellipsoidCechComplex',
          'wingComplex',
          'boxFiltration',
          'cubicalComplex'
        ]
      },
      {
        title: 'Shapes for drawing',
        functions: ['ellipsoids', 'wings']
      },
      {
        title: 'Persistence',
        blurb:
          'Each returns a diagram `{ pairs, scale, coeff }`, `pairs[k]` the pairs of `H_k` as ' +
          '`[birth, death, …]`, essential classes with `death = Infinity`. A builder\'s `…Persistence` ' +
          'function builds and reduces in one call and takes the builder\'s options plus `coeff` and ' +
          '`complex`.',
        functions: [
          'persistence',
          'ripsPersistence',
          'cechPersistence',
          'alphaPersistence',
          'kFoldCoverPersistence',
          'ellipsoidRipsPersistence',
          'ellipsoidCechPersistence',
          'wingPersistence',
          'boxFiltrationPersistence',
          'cubicalPersistence',
          'zigzagPersistence',
          'insertOp',
          'removeOp',
          'volumeOptimalCycles'
        ]
      },
      {
        title: 'Reading diagrams',
        blurb:
          'Functions of one diagram, or of one homology dimension\'s pairs (`D.pairs[k]`), and the ' +
          'distances between two diagrams of one dimension: the code, signatures, checks and messages ' +
          'of `@topolab/ot-wasm`\'s `diagramWasserstein` and `diagramBottleneck`.',
        functions: [
          'bettiNumbers',
          'bettiCurve',
          'persistenceLandscape',
          'persistenceImage',
          'diagramWasserstein',
          'diagramBottleneck'
        ]
      }
    ]
  },
  {
    specifier: '@topolab/tda-wasm/ladder',
    source: 'src/ladder.ts',
    groups: [
      {
        title: 'Loading',
        blurb: 'A WebAssembly module of its own (`@topolab/tda-wasm/ladder.wasm`), loaded apart from the root\'s.',
        functions: ['load', 'unload', 'isLoaded', 'version']
      },
      {
        title: 'Ladder filtrations',
        functions: [
          'ripsThinningLadder',
          'flattenLadderFiltration',
          'intervalApproximation',
          'connectedPersistenceDiagram',
          'intervalName',
          'decomposeCL4',
          'courseRank',
          'cl4Catalogue',
          'clnCatalogue'
        ]
      }
    ]
  },
  {
    specifier: '@topolab/tda-wasm/mapper',
    source: 'src/mapper/index.ts',
    groups: [
      {
        title: 'Mapper',
        blurb: 'Computed by the module (the Rust core): `await load()` first; `load` is the package root\'s, re-exported.',
        functions: ['load', 'mapper']
      }
    ]
  },
  {
    specifier: '@topolab/tda-wasm/experimental',
    source: 'src/experimental.ts',
    groups: [
      {
        title: 'Prepared complexes',
        blurb:
          'Experimental: may change or go away in any release. Uses the module the root\'s `load()` loaded; ' +
          'the handle owns native memory until `dispose()` or `unload()`.',
        functions: ['prepareComplex']
      }
    ]
  }
];

/**
 * Curated pointers from a function to the rows of WASM_HONESTY.md's
 * "Implementation facts" table that qualify it. Every label is checked
 * against WASM_HONESTY.md when the reference is generated, so renaming a row
 * there breaks `npm run docs:api` rather than leaving a dead pointer.
 */
const HONESTY = {
  ripsComplex: ['Rips', 'Emission order'],
  ripsPersistence: ['Rips', 'Rips representatives', 'Rust core', 'Rust core: limits'],
  cechComplex: ['Geometry provenance', 'Čech: filtration monotonicity'],
  cechPersistence: ['Delaunay–Čech', 'Geometry provenance', 'Čech: filtration monotonicity'],
  delaunayCechComplex: ['Delaunay–Čech', 'Geometry provenance'],
  alphaComplex: ['Alpha', 'Alpha cutoff', 'Geometry provenance'],
  alphaPersistence: ['Alpha', 'Alpha persistence'],
  coupledAlphaComplex: ['Coupled alpha'],
  witnessComplex: ['Witness'],
  kFoldCoverComplex: ['k-fold cover', 'k-fold cover degeneracy', 'k-fold cover: what it refuses'],
  kFoldCoverPersistence: ['k-fold cover'],
  ellipsoidRipsComplex: ['Ellipsoid complex', 'Ellipsoid solver', 'q = 1 equals Rips'],
  ellipsoidRipsPersistence: ['Ellipsoid complex'],
  ellipsoidCechComplex: ['Ellipsoidal Čech complex', 'Ellipsoidal Čech solver', 'Ellipsoidal Čech: filtration monotonicity'],
  ellipsoidCechPersistence: ['Ellipsoidal Čech complex'],
  ellipsoids: ['Ellipsoid complex', 'Ellipsoid oracles'],
  wingComplex: ['Wing'],
  wingPersistence: ['Wing'],
  wings: ['Wing'],
  boxFiltration: ['Box filtration', 'Box filtration: quantization', 'Box filtration: what it accepts'],
  boxFiltrationPersistence: ['Box filtration', 'Box filtration: quantization'],
  cubicalComplex: ['Cubical cells', 'Cubical axis order'],
  cubicalPersistence: ['Cubical axis order', 'Rust core', 'Rust core: limits'],
  persistence: ['Persistence of explicit complexes'],
  bettiNumbers: ['Betti numbers and curves'],
  bettiCurve: ['Betti numbers and curves'],
  zigzagPersistence: ['Zigzag engine', 'Zigzag JSON'],
  volumeOptimalCycles: ['Volume-optimal cycles'],
  diagramWasserstein: ['Wasserstein'],
  diagramBottleneck: ['Bottleneck']
};

// ---------------------------------------------------------------------------
// Source extraction
// ---------------------------------------------------------------------------

function program() {
  const files = ENTRY_POINTS.map((e) => join(ROOT, e.source));
  return ts.createProgram(files, {
    target: ts.ScriptTarget.ES2022,
    module: ts.ModuleKind.ESNext,
    moduleResolution: ts.ModuleResolutionKind.Node10,
    lib: ['lib.es2022.d.ts', 'lib.dom.d.ts'],
    strict: true,
    skipLibCheck: true,
    noEmit: true
  });
}

/**
 * Documentation as Markdown: `{@link X}` becomes `` `X` `` (a link the
 * checker resolves arrives as a linkName part, one it cannot as linkText).
 */
function docText(parts) {
  let out = '';
  let named = false;
  for (const p of parts ?? []) {
    if (p.kind === 'link') {
      if (p.text.startsWith('{@link')) named = false;
      continue;
    }
    if (p.kind === 'linkName') {
      out += `\`${p.text}\``;
      named = true;
    } else if (p.kind === 'linkText') {
      if (!named && p.text.trim()) out += `\`${p.text.trim()}\``;
    } else out += p.text;
  }
  return out.trim();
}

/** The first paragraph of a documentation comment, on one line. */
function firstParagraph(text) {
  return text.split(/\n\s*\n/)[0].replace(/\s*\n\s*/g, ' ').trim();
}

/** Words after which a full stop does not end a sentence. */
const ABBREVIATIONS = /(?:\bet al|\be\.g|\bi\.e|\bTrans|\bDef|\bEqs?|\bvs|\bcf|\bFig|\bProp|\bThm|\bVol|\bNo|\bJ|\bSoc|\bComput|\bAppl|\bMath|\bTopol|\bAnn|\bStat|[A-Z])$/;

/** The first sentence of the first paragraph, for the export tables. */
function firstSentence(text) {
  const para = firstParagraph(text);
  const re = /\.\s+(?=[A-Z(`'"])/g;
  let m;
  while ((m = re.exec(para)) !== null) {
    const before = para.slice(0, m.index);
    const open = (before.match(/\(/g) ?? []).length - (before.match(/\)/g) ?? []).length;
    const ticks = (before.match(/`/g) ?? []).length % 2;
    if (!ABBREVIATIONS.test(before) && open === 0 && ticks === 0) return `${before}.`;
  }
  return para;
}

/** Every paragraph, each on one line (lists and code kept as they are). */
function paragraphs(text) {
  return text
    .split(/\n\s*\n/)
    .map((p) => (/^\s*(-|\*|\d+\.|```)/m.test(p) ? p.trim() : p.replace(/\s*\n\s*/g, ' ').trim()))
    .filter(Boolean)
    .join('\n\n');
}

function oneLine(text) {
  return text.replace(/\s*\n\s*/g, ' ').replace(/\s{2,}/g, ' ').trim();
}

function exportsOf(checker, sf) {
  return checker.getExportsOfModule(checker.getSymbolAtLocation(sf)).map((s) => {
    const target = s.flags & ts.SymbolFlags.Alias ? checker.getAliasedSymbol(s) : s;
    return { name: s.name, symbol: target };
  });
}

function kindOf(symbol) {
  if (symbol.flags & ts.SymbolFlags.Function) return 'function';
  if (symbol.flags & ts.SymbolFlags.Variable) return 'constant';
  if (symbol.flags & ts.SymbolFlags.Interface) return 'interface';
  if (symbol.flags & ts.SymbolFlags.TypeAlias) return 'type';
  return 'other';
}

function describeFunction(checker, name, symbol) {
  const decls = symbol.getDeclarations().filter(ts.isFunctionDeclaration);
  const signatures = decls
    .filter((d) => d.body === undefined || decls.length === 1)
    .map((d) => checker.getSignatureFromDeclaration(d));
  const lines = signatures.map((sig) => {
    const params = sig.getParameters().map((p) => {
      const d = p.valueDeclaration;
      const optional = d && (d.questionToken || d.initializer) ? '?' : '';
      let type = checker.typeToString(checker.getTypeOfSymbolAtLocation(p, d), d, ts.TypeFormatFlags.NoTruncation);
      if (optional) type = type.replace(/ \| undefined$/, '');
      return `${p.name}${optional}: ${type}`;
    });
    const ret = checker.typeToString(sig.getReturnType(), undefined, ts.TypeFormatFlags.NoTruncation);
    return `${name}(${params.join(', ')}): ${ret}`;
  });
  const sig0 = signatures[0];
  const short = `${name}(${sig0
    .getParameters()
    .map((p) => (p.valueDeclaration && (p.valueDeclaration.questionToken || p.valueDeclaration.initializer) ? `${p.name}?` : p.name))
    .join(', ')})`;
  const doc = docText(symbol.getDocumentationComment(checker));
  // the options: the properties of a parameter named opts/options whose type is an interface
  const options = [];
  for (const p of sig0.getParameters()) {
    if (p.name !== 'opts' && p.name !== 'options') continue;
    const type = checker.getNonNullableType(checker.getTypeOfSymbolAtLocation(p, p.valueDeclaration));
    const typeName = checker.typeToString(type);
    for (const prop of checker.getPropertiesOfType(type)) {
      const d = prop.valueDeclaration;
      const optional = prop.flags & ts.SymbolFlags.Optional ? '?' : '';
      const propType = checker.typeToString(checker.getTypeOfSymbolAtLocation(prop, d), d, ts.TypeFormatFlags.NoTruncation)
        .replace(/ \| undefined$/, '');
      options.push({ name: prop.name, optional, type: propType, doc: oneLine(docText(prop.getDocumentationComment(checker))) });
    }
    options.typeName = typeName;
  }
  return { lines, short, doc, options };
}

// ---------------------------------------------------------------------------
// WASM_HONESTY.md pointers
// ---------------------------------------------------------------------------

function honestyRowLabels() {
  const labels = new Set();
  let section = '';
  for (const line of readFileSync(HONESTY_FILE, 'utf8').split('\n')) {
    const heading = /^#{2,3}\s+(.*)$/.exec(line);
    if (heading) {
      section = heading[1].trim();
      continue;
    }
    if (!/^Implementation facts/.test(section)) continue;
    const row = /^\|\s*([^|]+?)\s*\|/.exec(line);
    if (!row) continue;
    const label = row[1];
    if (label === 'Area' || /^-+$/.test(label)) continue;
    labels.add(label);
  }
  return labels;
}

function honestyPointer(name, known) {
  const labels = HONESTY[name];
  if (!labels) return null;
  for (const label of labels) {
    if (!known.has(label)) {
      throw new Error(
        `WASM_HONESTY.md has no "Implementation facts" row labelled "${label}" ` +
          `(referenced for ${name} in scripts/gen-api-reference.mjs)`
      );
    }
  }
  return '`WASM_HONESTY.md` § Implementation facts: ' + labels.map((l) => `**${l}**`).join(', ');
}

// ---------------------------------------------------------------------------
// Rendering
// ---------------------------------------------------------------------------

export function generate() {
  const prog = program();
  const checker = prog.getTypeChecker();
  const known = honestyRowLabels();
  const out = [];
  const counts = {};
  out.push(BEGIN_MARKER);
  out.push('');
  out.push('<!-- Generated by scripts/gen-api-reference.mjs from src/index.ts, src/ladder.ts,');
  out.push('     src/mapper/index.ts and src/experimental.ts. Do not edit by hand: run `npm run docs:api`. -->');
  out.push('');
  for (const entry of ENTRY_POINTS) {
    const sf = prog.getSourceFile(join(ROOT, entry.source));
    const exported = exportsOf(checker, sf).sort((a, b) => a.name.localeCompare(b.name));
    counts[entry.specifier] = exported.length;
    out.push(`### \`${entry.specifier}\``);
    out.push('');
    out.push('| Export | Kind | What it is |');
    out.push('|---|---|---|');
    for (const e of exported) {
      const doc = firstSentence(docText(e.symbol.getDocumentationComment(checker)));
      out.push(`| \`${e.name}\` | ${kindOf(e.symbol)} | ${doc.replace(/\|/g, '\\|')} |`);
    }
    out.push('');
    const functions = new Map(exported.filter((e) => kindOf(e.symbol) === 'function').map((e) => [e.name, e]));
    const assigned = new Set();
    for (const group of entry.groups) {
      out.push(`#### ${group.title} (\`${entry.specifier}\`)`);
      out.push('');
      if (group.blurb) {
        out.push(group.blurb);
        out.push('');
      }
      for (const name of group.functions) {
        const e = functions.get(name);
        if (!e) throw new Error(`group "${group.title}" lists ${name}, which ${entry.specifier} does not export as a function`);
        if (assigned.has(name)) throw new Error(`${name} is listed twice in ${entry.specifier}`);
        assigned.add(name);
        const f = describeFunction(checker, name, e.symbol);
        out.push(`##### \`${f.short}\``);
        out.push('');
        out.push('```typescript');
        for (const line of f.lines) out.push(line);
        out.push('```');
        out.push('');
        if (f.doc) {
          out.push(paragraphs(f.doc));
          out.push('');
        }
        if (f.options.length) {
          out.push(`Options (\`${f.options.typeName}\`):`);
          out.push('');
          for (const o of f.options) {
            out.push(`- \`${o.name}${o.optional}: ${o.type}\`${o.doc ? ` — ${o.doc}` : ''}`);
          }
          out.push('');
        }
        const pointer = honestyPointer(name, known);
        if (pointer) {
          out.push(`Honesty: ${pointer}`);
          out.push('');
        }
      }
    }
    const unassigned = [...functions.keys()].filter((n) => !assigned.has(n));
    if (unassigned.length) {
      throw new Error(
        `${entry.specifier} exports functions in no group: ${unassigned.join(', ')}. Add them to ENTRY_POINTS in scripts/gen-api-reference.mjs.`
      );
    }
  }
  out.push(END_MARKER);
  return { section: out.join('\n'), counts };
}

export function spliceReadme(readmeText, section) {
  const begin = readmeText.indexOf(BEGIN_MARKER);
  const end = readmeText.indexOf(END_MARKER);
  if (begin === -1 || end === -1) {
    throw new Error(`README.md is missing the generated-section markers ${BEGIN_MARKER} / ${END_MARKER}`);
  }
  return readmeText.slice(0, begin) + section + readmeText.slice(end + END_MARKER.length);
}

function main() {
  const check = process.argv.includes('--check');
  const { section, counts } = generate();
  const current = readFileSync(README, 'utf8');
  const next = spliceReadme(current, section);
  const summary = Object.entries(counts)
    .map(([k, v]) => `${k}: ${v}`)
    .join(', ');
  if (check) {
    if (current !== next) {
      console.error('README.md API Reference is stale. Run `npm run docs:api` and commit the result.');
      process.exit(1);
    }
    console.log(`README.md API Reference is up to date (${summary} exports).`);
    return;
  }
  if (current === next) {
    console.log(`README.md API Reference already up to date (${summary} exports).`);
    return;
  }
  writeFileSync(README, next);
  console.log(`README.md API Reference regenerated (${summary} exports).`);
}

if (process.argv[1] && fileURLToPath(import.meta.url) === process.argv[1]) {
  main();
}
