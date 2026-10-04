#!/usr/bin/env node
/**
 * Generate the README "API Reference" method list from the wrapper source.
 *
 * Reads src/persistent_cohomology.ts with the TypeScript compiler API, takes
 * every public method of GudhiPersistentCohomology together with its JSDoc,
 * groups the methods by capability, and splices the result into README.md
 * between the generated-section markers. Re-running is idempotent.
 *
 *   node scripts/gen-api-reference.mjs          write README.md
 *   node scripts/gen-api-reference.mjs --check   exit 1 if README.md is stale
 */

import { readFileSync, writeFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import ts from 'typescript';

const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..');
const SOURCE = join(ROOT, 'src', 'persistent_cohomology.ts');
const README = join(ROOT, 'README.md');
const HONESTY_FILE = join(ROOT, 'WASM_HONESTY.md');

export const BEGIN_MARKER = '<!-- BEGIN GENERATED API REFERENCE -->';
export const END_MARKER = '<!-- END GENERATED API REFERENCE -->';

const CLASS_NAME = 'GudhiPersistentCohomology';

/**
 * Capability groups, in the order they are emitted. Every public method must
 * appear in exactly one group; an unassigned method is an error, so adding a
 * wrapper method forces a decision about where it belongs.
 */
const GROUPS = [
  {
    title: 'Simplicial complexes',
    blurb:
      'Builders that return a filtered complex. Read the filtration convention ' +
      'in each entry before comparing diagrams across builders: they do not all ' +
      'use the same scale.',
    methods: [
      'computeCechComplex',
      'computeDelaunayCechComplex',
      'computeEllipsoidRipsComplex',
      'computeEllipsoidCechComplex',
      'computeEllipsoidGeometry',
      'computeWingComplex',
      'computeWingGeometry',
      'computeBoxFiltration',
      'computeEuclideanWitnessComplex'
    ]
  },
  {
    title: 'Persistent homology and persistence representations',
    blurb:
      'Persistence of a complex you already built, and the vectorisations ' +
      'built on top of a diagram.',
    methods: [
      'computePersistence',
      'computeBettiNumbers',
      'computeBettiCurve',
      'computePersistenceLandscape',
      'computePersistenceImage'
    ]
  },
  {
    title: 'Rips',
    blurb:
      '`computeRipsComplex*` build the complex (GUDHI `Rips_complex`, a ' +
      'simplex tree). `computeRipsPersistence*` compute the diagram directly, ' +
      'without a complex, with the Rust core linked into the module; the ' +
      'values are GUDHI\'s. `computeRipsPersistenceRipserWithRepresentatives*` ' +
      '(vendored Ripser, double values) return the same pairs plus a ' +
      'representative cycle per finite pair.',
    methods: [
      'computeRipsComplex',
      'computeRipsComplexFromDistanceMatrix',
      'computeRipsPersistence',
      'computeRipsPersistenceFromDistanceMatrix',
      'computeRipsPersistenceRipserWithRepresentatives',
      'computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix'
    ]
  },
  {
    title: 'Alpha complexes',
    blurb:
      'Weighted alpha complex over the Geogram kernel. Filtration values are ' +
      'squared radii. For the complex and its persistence in one call, use ' +
      '`computeWeightedAlphaPipeline` below.',
    methods: ['computeWeightedAlphaComplex']
  },
  {
    title: 'Cubical complexes',
    blurb:
      '`dimensions[0]` is the fastest-varying axis: `[width, height]` for a ' +
      'row-major image, `[width, height, depth]` for a row-major volume. ' +
      'Persistence of 2D and 3D grids runs the Rust core; other dimensions run ' +
      'GUDHI\'s bitmap complex.',
    methods: [
      'computeCubicalComplex',
      'computeCubicalComplex2D',
      'computeCubicalComplex3D',
      'computeCubicalPersistence',
      'computeCubicalPersistence2D',
      'computeCubicalPersistenceFromVertices2D'
    ]
  },
  {
    title: 'Zigzag persistence',
    blurb:
      'Two backends with the same contract and the same output. The default ' +
      'pair reduces the zigzag directly; the `*Fast` pair converts to an ' +
      'ordinary filtration first (Z/2 only, no representative cycles).',
    methods: [
      'computeZigzagPersistence',
      'computeFilteredZigzagPersistence',
      'computeZigzagPersistenceFast',
      'computeFilteredZigzagPersistenceFast'
    ]
  },
  {
    title: 'k-fold cover (multicover)',
    blurb: 'Exact order-k Delaunay nerve, 3D unweighted points only.',
    methods: ['computeKFoldCoverComplex']
  },
  {
    title: 'Volume-optimal cycles',
    blurb:
      'Inverse persistent homology: given a pair, the cycle that bounds the ' +
      'smallest volume. Merge-tree path only — (n-1)-homology on convex ' +
      'triangulations in R^n.',
    methods: ['computeVolumeOptimalCycle', 'computeVolumeOptimalCyclesMergeTree']
  },
  {
    title: 'Distances between diagrams',
    blurb:
      'Exact distances, by the Rust core: the bottleneck distance (augmenting ' +
      'paths over a k-d tree) and the q-Wasserstein distance (network simplex ' +
      'on the diagonal-augmented transport problem). The `*Greedy` methods are ' +
      'the older one-sided approximation and are not optimal transport.',
    methods: [
      'computeBottleneckDistance',
      'computeBottleneckDistanceForDimension',
      'computeWassersteinDistance',
      'computeWassersteinDistanceForDimension',
      'computeWassersteinDistanceGreedy',
      'computeWassersteinDistanceForDimensionGreedy'
    ]
  },
  {
    title: 'Typed-array results, fused build + persistence, and complex handles',
    blurb:
      'The same complexes and pairs as the object methods above, bit for bit, ' +
      'without crossing the JS/wasm boundary once per simplex (one exception: for ' +
      'points in dimension 1 to 3 `computeCechPipeline` and `buildCechComplexHandle` ' +
      'hold the Delaunay–Čech complex, whose diagram is the Čech diagram). `compute*Flat` ' +
      'returns the complex as typed arrays (`.flat`: `vertices` Int32Array, ' +
      '`offsets` Uint32Array of length n + 1, `filtrations` Float64Array) and ' +
      'builds `.simplices` objects only on first read. `compute*Pipeline` builds ' +
      'the complex and its persistence in one call and copies the complex out ' +
      'only with `{ withSimplices: true }`. `build*Handle` keeps the simplex tree ' +
      'in wasm until `dispose()`; the wasm heap is invisible to the JS collector, ' +
      'so dispose (or `using`) is the contract and the finalizer is only a net.',
    methods: [
      'computeRipsComplexFlat',
      'computeRipsPipeline',
      'buildRipsComplexHandle',
      'computeWeightedAlphaComplexFlat',
      'computeWeightedAlphaPipeline',
      'buildWeightedAlphaComplexHandle',
      'computeCechComplexFlat',
      'computeCechPipeline',
      'buildCechComplexHandle',
      'computeDelaunayCechComplexFlat',
      'computeDelaunayCechPipeline',
      'buildDelaunayCechComplexHandle',
      'computeEllipsoidRipsComplexFlat',
      'computeEllipsoidRipsPipeline',
      'buildEllipsoidRipsComplexHandle',
      'computeEllipsoidCechComplexFlat',
      'computeEllipsoidCechPipeline',
      'buildEllipsoidCechComplexHandle',
      'computeWingComplexFlat',
      'computeWingPipeline',
      'buildWingComplexHandle',
      'computeBoxFiltrationFlat',
      'computeBoxFiltrationPipeline',
      'buildBoxFiltrationHandle',
      'computeKFoldCoverComplexFlat',
      'computeKFoldCoverPipeline',
      'buildKFoldCoverComplexHandle',
      'computePersistenceFlat',
      'complexHandleCount'
    ]
  },
  {
    title: 'Lifecycle and utilities',
    blurb: 'Module loading and teardown. Every other method throws until `initialize()` resolves.',
    methods: ['initialize', 'isInitialized', 'dispose']
  }
];

// ---------------------------------------------------------------------------
// Source extraction
// ---------------------------------------------------------------------------

function isPublic(member) {
  const modifiers = ts.getModifiers(member) || [];
  return !modifiers.some(
    (m) =>
      m.kind === ts.SyntaxKind.PrivateKeyword ||
      m.kind === ts.SyntaxKind.ProtectedKeyword
  );
}

function jsDocOf(member) {
  const blocks = member.jsDoc || [];
  const block = blocks[blocks.length - 1];
  if (!block) return { summary: '', params: new Map(), returns: '' };

  // {@link foo} arrives as a JSDocLink node whose target is in `name`, not in
  // `text`; joining only `text` would silently drop the referenced symbol.
  const commentText = (comment) => {
    if (typeof comment === 'string') return comment;
    if (!comment) return '';
    return comment
      .map((part) => {
        if (ts.isJSDocLink(part) || ts.isJSDocLinkCode(part) || ts.isJSDocLinkPlain(part)) {
          const target = part.name ? part.name.getText() : '';
          const rest = (part.text ?? '').trim();
          const label = [target, rest].filter(Boolean).join(' ');
          return label ? `\`${label}\`` : '';
        }
        return part.text ?? '';
      })
      .join('');
  };

  const full = commentText(block.comment).trim();
  // Summary = first paragraph only; the rest stays in the source.
  const summary = full.split(/\n\s*\n/)[0].replace(/\s*\n\s*/g, ' ').trim();

  const params = new Map();
  let returns = '';
  for (const tag of block.tags || []) {
    if (ts.isJSDocParameterTag(tag)) {
      params.set(tag.name.getText(), commentText(tag.comment).replace(/\s*\n\s*/g, ' ').trim());
    } else if (ts.isJSDocReturnTag(tag)) {
      returns = commentText(tag.comment).replace(/\s*\n\s*/g, ' ').trim();
    }
  }
  return { summary, params, returns };
}

function normaliseType(text) {
  return text.replace(/\s*\n\s*/g, ' ').replace(/\s{2,}/g, ' ').trim();
}

function extractMethods() {
  const source = readFileSync(SOURCE, 'utf8');
  const sf = ts.createSourceFile(SOURCE, source, ts.ScriptTarget.Latest, true);

  let cls;
  sf.forEachChild((node) => {
    if (ts.isClassDeclaration(node) && node.name && node.name.text === CLASS_NAME) {
      cls = node;
    }
  });
  if (!cls) throw new Error(`class ${CLASS_NAME} not found in ${SOURCE}`);

  const methods = [];
  for (const member of cls.members) {
    if (!ts.isMethodDeclaration(member)) continue;
    if (!isPublic(member)) continue;
    const name = member.name.getText(sf);
    if (name.startsWith('_')) continue;

    const isAsync = (ts.getModifiers(member) || []).some(
      (m) => m.kind === ts.SyntaxKind.AsyncKeyword
    );

    const parameters = member.parameters.map((p) => ({
      name: p.name.getText(sf),
      type: p.type ? normaliseType(p.type.getText(sf)) : 'any',
      optional: Boolean(p.questionToken) || Boolean(p.initializer),
      initializer: p.initializer ? normaliseType(p.initializer.getText(sf)) : null
    }));

    const returnType = member.type ? normaliseType(member.type.getText(sf)) : 'void';
    methods.push({ name, isAsync, parameters, returnType, doc: jsDocOf(member) });
  }
  return methods;
}

// ---------------------------------------------------------------------------
// WASM_HONESTY.md pointers
// ---------------------------------------------------------------------------

/**
 * Curated pointers from a wrapper method to the row of WASM_HONESTY.md that
 * qualifies it. Keys are exact method names or `prefix*` globs. Values are row
 * labels from the "Implementation facts" table, or the literal
 * NOT_TO_CLAIM for methods whose caveat lives in "What not to claim" instead.
 *
 * Every label is checked against WASM_HONESTY.md when the reference is
 * generated, so renaming a row there breaks `npm run docs:api` rather than
 * leaving a dead pointer in the README.
 */
const NOT_TO_CLAIM = Symbol('what-not-to-claim');

const HONESTY = [
  // Typed-array / fused / handle variants: the builder's own rows plus the ABI
  // row. Listed first because the lookup takes the first matching pattern.
  ['computeWeightedAlphaComplexFlat', ['Alpha', 'Flat typed-array ABI']],
  ['computeWeightedAlphaPipeline', ['Alpha', 'Flat typed-array ABI']],
  ['buildWeightedAlphaComplexHandle', ['Alpha', 'Flat typed-array ABI']],
  ['computeKFoldCoverComplexFlat', ['k-fold cover', 'Flat typed-array ABI']],
  ['computeKFoldCoverPipeline', ['k-fold cover', 'Flat typed-array ABI']],
  ['buildKFoldCoverComplexHandle', ['k-fold cover', 'Flat typed-array ABI']],
  ['computeRipsComplexFlat', ['Rips', 'Flat typed-array ABI']],
  ['computeRipsPipeline', ['Rips', 'Flat typed-array ABI']],
  ['buildRipsComplexHandle', ['Rips', 'Flat typed-array ABI']],
  ['computeCechComplexFlat', ['Geometry provenance', 'Čech: filtration monotonicity', 'Flat typed-array ABI']],
  ['computeCechPipeline', ['Delaunay–Čech', 'Geometry provenance', 'Čech: filtration monotonicity', 'Flat typed-array ABI']],
  ['buildCechComplexHandle', ['Delaunay–Čech', 'Geometry provenance', 'Čech: filtration monotonicity', 'Flat typed-array ABI']],
  ['computeDelaunayCechComplexFlat', ['Delaunay–Čech', 'Flat typed-array ABI']],
  ['computeDelaunayCechPipeline', ['Delaunay–Čech', 'Flat typed-array ABI']],
  ['buildDelaunayCechComplexHandle', ['Delaunay–Čech', 'Flat typed-array ABI']],
  ['computeEllipsoidRipsComplexFlat', ['Ellipsoid complex', 'Flat typed-array ABI']],
  ['computeEllipsoidRipsPipeline', ['Ellipsoid complex', 'Flat typed-array ABI']],
  ['buildEllipsoidRipsComplexHandle', ['Ellipsoid complex', 'Flat typed-array ABI']],
  ['computeEllipsoidCechComplexFlat', ['Ellipsoidal \u010cech complex', 'Flat typed-array ABI']],
  ['computeEllipsoidCechPipeline', ['Ellipsoidal \u010cech complex', 'Flat typed-array ABI']],
  ['buildEllipsoidCechComplexHandle', ['Ellipsoidal \u010cech complex', 'Flat typed-array ABI']],
  ['computeWingComplexFlat', ['Wing', 'Flat typed-array ABI']],
  ['computeWingPipeline', ['Wing', 'Flat typed-array ABI']],
  ['buildWingComplexHandle', ['Wing', 'Flat typed-array ABI']],
  ['computeBoxFiltrationFlat', ['Box filtration', 'Box filtration: quantization', 'Flat typed-array ABI']],
  ['computeBoxFiltrationPipeline', ['Box filtration', 'Box filtration: quantization', 'Flat typed-array ABI']],
  ['buildBoxFiltrationHandle', ['Box filtration', 'Box filtration: quantization', 'Flat typed-array ABI']],
  ['computePersistenceFlat', ['Flat typed-array ABI', 'Persistence of explicit complexes']],
  ['computePersistence', ['Persistence of explicit complexes']],
  ['computeBettiNumbers', ['Persistence of explicit complexes']],
  ['computeBettiCurve', ['Persistence of explicit complexes']],
  ['complexHandleCount', ['Flat typed-array ABI']],
  ['computeCechComplex', ['Geometry provenance', 'Čech: filtration monotonicity']],
  ['computeDelaunayCechComplex', ['Delaunay–Čech', 'Geometry provenance']],
  ['computeWeightedAlphaComplex', ['Alpha', 'Alpha cutoff', 'Geometry provenance']],
  ['computeKFoldCoverComplex', ['k-fold cover', 'k-fold cover degeneracy', 'k-fold cover: what it refuses']],
  ['computeRipsComplex', ['Rips']],
  ['computeRipsComplexFromDistanceMatrix', ['Rips']],
  ['computeRipsPersistenceRipserWithRepresentatives*', ['Rips', 'Ripser representative cycles']],
  ['computeRipsPersistence*', ['Rips', 'Rust core', 'Rust core: limits']],
  ['computeEllipsoidRipsComplex', ['Ellipsoid complex', 'Ellipsoid solver', 'q = 1 equals Rips']],
  ['computeEllipsoidCechComplex', ['Ellipsoidal \u010cech complex', 'Ellipsoidal \u010cech solver', 'Ellipsoidal \u010cech: filtration monotonicity']],
  ['computeEllipsoidGeometry', ['Ellipsoid complex', 'Ellipsoid oracles']],
  ['computeWingComplex', ['Wing']],
  ['computeWingGeometry', ['Wing']],
  ['computeBoxFiltration', ['Box filtration', 'Box filtration: quantization', 'Box filtration: what it accepts']],
  ['computeEuclideanWitnessComplex', ['Witness']],
  ['computeCubicalPersistence*', ['Cubical axis order', 'Rust core', 'Rust core: limits']],
  ['computeCubical*', ['Cubical axis order']],
  ['computeZigzagPersistenceFast', ['Zigzag backends', 'Zigzag fast path: what it buys', 'Zigzag fast path: what it does not do']],
  ['computeFilteredZigzagPersistenceFast', ['Zigzag backends', 'Zigzag fast path: what it buys', 'Zigzag fast path: what it does not do']],
  ['computeZigzagPersistence', ['Zigzag backends', 'Zigzag JSON']],
  ['computeFilteredZigzagPersistence', ['Zigzag backends', 'Zigzag JSON']],
  ['computeVolumeOptimalCycle*', [NOT_TO_CLAIM]],
  ['computeWassersteinDistanceGreedy', ['Wasserstein']],
  ['computeWassersteinDistanceForDimensionGreedy', ['Wasserstein']],
  ['computeWasserstein*', ['Wasserstein', 'Wasserstein: size limit']],
  ['computeBottleneck*', ['Bottleneck']]
];

function honestyRowLabels() {
  const labels = new Set();
  let section = '';
  let sawNotToClaim = false;
  for (const line of readFileSync(HONESTY_FILE, 'utf8').split('\n')) {
    const heading = /^#{2,3}\s+(.*)$/.exec(line);
    if (heading) {
      section = heading[1].trim();
      if (/^What not to claim/.test(section)) sawNotToClaim = true;
      continue;
    }
    if (!/^Implementation facts/.test(section)) continue;
    const row = /^\|\s*([^|]+?)\s*\|/.exec(line);
    if (!row) continue;
    const label = row[1];
    if (label === 'Area' || /^-+$/.test(label)) continue;
    labels.add(label);
  }
  if (!sawNotToClaim) {
    throw new Error('WASM_HONESTY.md has no "What not to claim" section');
  }
  return labels;
}

/** method name -> one-line pointer, or undefined. */
function honestyIndex(methodNames) {
  const known = honestyRowLabels();
  const index = new Map();

  for (const [pattern, labels] of HONESTY) {
    for (const label of labels) {
      if (label === NOT_TO_CLAIM) continue;
      if (!known.has(label)) {
        throw new Error(
          `WASM_HONESTY.md has no "Implementation facts" row labelled "${label}" ` +
            `(referenced for ${pattern} in scripts/gen-api-reference.mjs)`
        );
      }
    }
  }

  const matches = (pattern, name) =>
    pattern.endsWith('*') ? name.startsWith(pattern.slice(0, -1)) : pattern === name;

  for (const name of methodNames) {
    const entry = HONESTY.find(([pattern]) => matches(pattern, name));
    if (!entry) continue;
    const [, labels] = entry;
    if (labels.length === 1 && labels[0] === NOT_TO_CLAIM) {
      index.set(name, '`WASM_HONESTY.md` \u00a7 What not to claim');
      continue;
    }
    index.set(
      name,
      '`WASM_HONESTY.md` \u00a7 Implementation facts: ' +
        labels.filter((l) => l !== NOT_TO_CLAIM).map((l) => `**${l}**`).join(', ')
    );
  }

  const unpointed = methodNames.filter((n) => !index.has(n));
  return { index, unpointed };
}

// ---------------------------------------------------------------------------
// Rendering
// ---------------------------------------------------------------------------

function signature(method) {
  const params = method.parameters
    .map((p) => {
      const q = p.questionRendered ?? (p.optional && !p.initializer ? '?' : '');
      const init = p.initializer ? ` = ${p.initializer}` : '';
      return `${p.name}${q}: ${p.type}${init}`;
    })
    .join(', ');
  const prefix = method.isAsync ? 'async ' : '';
  return `${prefix}${method.name}(${params}): ${method.returnType}`;
}

function shortSignature(method) {
  const params = method.parameters
    .map((p) => (p.optional ? `${p.name}?` : p.name))
    .join(', ');
  return `${method.name}(${params})`;
}

function render(methods, honesty) {
  const byName = new Map(methods.map((m) => [m.name, m]));
  const assigned = new Set();
  const out = [];

  out.push(BEGIN_MARKER);
  out.push('');
  out.push('<!-- Generated by scripts/gen-api-reference.mjs from src/persistent_cohomology.ts.');
  out.push('     Do not edit by hand: run `npm run docs:api`. -->');
  out.push('');
  out.push(`### Methods of \`${CLASS_NAME}\``);
  out.push('');
  out.push(
    `All ${methods.length} public methods, grouped by capability. Every method ` +
      'except `initialize`, `isInitialized` and `dispose` throws if the module ' +
      'has not been initialized.'
  );
  out.push('');

  for (const group of GROUPS) {
    out.push(`#### ${group.title}`);
    out.push('');
    if (group.blurb) {
      out.push(group.blurb);
      out.push('');
    }
    for (const name of group.methods) {
      const method = byName.get(name);
      if (!method) {
        throw new Error(
          `group "${group.title}" lists ${name}, which is not a public method of ${CLASS_NAME}`
        );
      }
      if (assigned.has(name)) {
        throw new Error(`${name} is listed in more than one group`);
      }
      assigned.add(name);

      out.push(`##### \`${shortSignature(method)}\``);
      out.push('');
      out.push('```typescript');
      out.push(signature(method));
      out.push('```');
      out.push('');
      if (method.doc.summary) {
        out.push(method.doc.summary);
        out.push('');
      }
      if (method.parameters.length > 0) {
        out.push('Parameters:');
        out.push('');
        for (const p of method.parameters) {
          const described = method.doc.params.get(p.name);
          const tail = described ? ` — ${described}` : '';
          const opt = p.initializer
            ? ` (optional, default \`${p.initializer}\`)`
            : p.optional
              ? ' (optional)'
              : '';
          out.push(`- \`${p.name}: ${p.type}\`${opt}${tail}`);
        }
        out.push('');
      }
      const returnNote = method.doc.returns ? ` — ${method.doc.returns}` : '';
      out.push(`Returns \`${method.returnType}\`${returnNote}`);
      out.push('');
      const pointer = honesty.get(name);
      if (pointer) {
        out.push(`Honesty: ${pointer}`);
        out.push('');
      }
    }
  }

  const unassigned = methods.map((m) => m.name).filter((n) => !assigned.has(n));
  if (unassigned.length > 0) {
    throw new Error(
      `public methods not assigned to any capability group: ${unassigned.join(', ')}. ` +
        'Add them to GROUPS in scripts/gen-api-reference.mjs.'
    );
  }

  out.push(END_MARKER);
  return out.join('\n');
}

export function generate() {
  const methods = extractMethods();
  const { index, unpointed } = honestyIndex(methods.map((m) => m.name));
  return { section: render(methods, index), count: methods.length, unpointed };
}

export function spliceReadme(readmeText, section) {
  const begin = readmeText.indexOf(BEGIN_MARKER);
  const end = readmeText.indexOf(END_MARKER);
  if (begin === -1 || end === -1) {
    throw new Error(
      `README.md is missing the generated-section markers ${BEGIN_MARKER} / ${END_MARKER}`
    );
  }
  return (
    readmeText.slice(0, begin) + section + readmeText.slice(end + END_MARKER.length)
  );
}

function main() {
  const check = process.argv.includes('--check');
  const { section, count } = generate();
  const current = readFileSync(README, 'utf8');
  const next = spliceReadme(current, section);

  if (check) {
    if (current !== next) {
      console.error(
        'README.md API Reference is stale. Run `npm run docs:api` and commit the result.'
      );
      process.exit(1);
    }
    console.log(`README.md API Reference is up to date (${count} methods).`);
    return;
  }

  if (current === next) {
    console.log(`README.md API Reference already up to date (${count} methods).`);
    return;
  }
  writeFileSync(README, next);
  console.log(`README.md API Reference regenerated (${count} methods).`);
}

if (process.argv[1] && fileURLToPath(import.meta.url) === process.argv[1]) {
  main();
}
